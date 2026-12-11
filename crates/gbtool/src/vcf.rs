//! Parallel scan of bgzipped VCFs (1000 Genomes Phase 3) into opensourcegenome genotype bytes.
//!
//! BGZF blocks are found by walking their headers, decompressed in batches on a rayon pool, and
//! each batch parses the lines that start inside it (reading into the next block for the tail
//! of its last line). Output, in a directory: `samples.txt`, `sites.tsv` (chrom, pos, ref, alt,
//! A code, B code) and `matrix.u8`, one row of sample bytes per kept site (site-major).

use genobits::osg;
use libdeflater::Decompressor;
use rayon::prelude::*;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

const BATCH: usize = 48;

fn blocks(data: &[u8]) -> Vec<(usize, usize, usize)> {
    // (offset, compressed length, uncompressed length)
    let mut out = Vec::new();
    let mut at = 0;
    while at + 18 <= data.len() {
        assert!(data[at] == 0x1f && data[at + 1] == 0x8b && data[at + 12] == b'B' && data[at + 13] == b'C', "not BGZF at {at}");
        let bsize = u16::from_le_bytes([data[at + 16], data[at + 17]]) as usize + 1;
        let isize = u32::from_le_bytes(data[at + bsize - 4..at + bsize].try_into().unwrap()) as usize;
        out.push((at, bsize, isize));
        at += bsize;
    }
    out
}

fn inflate(d: &mut Decompressor, data: &[u8], b: (usize, usize, usize), out: &mut Vec<u8>) {
    let start = out.len();
    out.resize(start + b.2, 0);
    let n = d.deflate_decompress(&data[b.0 + 18..b.0 + b.1 - 8], &mut out[start..]).expect("inflate");
    assert_eq!(n, b.2);
}

/// Allele code of a VCF allele at a site whose alleles are `all` (ref first).
fn allele_code(allele: &[u8], all: &[&[u8]]) -> u8 {
    if allele.len() == 1 && all.iter().all(|a| a.len() == 1) {
        return osg::code(allele[0]);
    }
    if allele.starts_with(b"<") {
        return if allele.starts_with(b"<DEL") || allele.starts_with(b"<CN0") { osg::D } else if allele.starts_with(b"<INS") { osg::I } else { osg::OTHER };
    }
    let lens: Vec<usize> = all.iter().filter(|a| !a.starts_with(b"<")).map(|a| a.len()).collect();
    let (lo, hi) = (lens.iter().min().copied().unwrap_or(1), lens.iter().max().copied().unwrap_or(1));
    if lo == hi {
        osg::OTHER
    } else if allele.len() == hi {
        osg::I
    } else {
        osg::D
    }
}

pub struct SiteRow {
    pub chrom: String,
    pub pos: u32,
    /// rsID number from the ID column (0 = none).
    pub rsid: u32,
    pub reference: String,
    pub alt: String,
    pub a: u8,
    pub b: u8,
    pub snp: bool,
    pub row: Vec<u8>,
}

fn parse_line(line: &[u8], n_samples: usize, keep: Option<&HashSet<(String, u32)>>) -> Option<SiteRow> {
    let mut f = line.splitn(10, |&c| c == b'\t');
    let chrom = std::str::from_utf8(f.next()?).ok()?;
    let pos: u32 = std::str::from_utf8(f.next()?).ok()?.parse().ok()?;
    if let Some(k) = keep {
        if !k.contains(&(chrom.to_string(), pos)) {
            return None;
        }
    }
    let id = f.next()?;
    let rsid = id.strip_prefix(b"rs").and_then(|d| {
        let d = &d[..d.iter().position(|c| !c.is_ascii_digit()).unwrap_or(d.len())];
        std::str::from_utf8(d).ok()?.parse().ok()
    });
    let reference = f.next()?;
    let alt = f.next()?;
    let (_q, _filt, _info, _fmt) = (f.next()?, f.next()?, f.next()?, f.next()?);
    let gts = f.next()?;
    let mut all: Vec<&[u8]> = vec![reference];
    all.extend(alt.split(|&c| c == b','));
    let codes: Vec<u8> = all.iter().map(|a| allele_code(a, &all)).collect();
    let snp = all.len() == 2 && all.iter().all(|a| a.len() == 1);
    let mut row = Vec::with_capacity(n_samples);
    for field in gts.split(|&c| c == b'\t') {
        let field = field.strip_suffix(b"\n").unwrap_or(field);
        row.push(gt_byte(field, &codes));
    }
    assert_eq!(row.len(), n_samples, "sample count at {chrom}:{pos}");
    Some(SiteRow {
        chrom: chrom.to_string(),
        pos,
        rsid: rsid.unwrap_or(0),
        reference: String::from_utf8_lossy(reference).into(),
        alt: String::from_utf8_lossy(alt).into(),
        a: codes[0],
        b: codes.get(1).copied().unwrap_or(0),
        snp,
        row,
    })
}

#[inline]
fn gt_byte(field: &[u8], codes: &[u8]) -> u8 {
    let gt = field.split(|&c| c == b':').next().unwrap_or(b".");
    let mut idx = [usize::MAX; 2];
    let mut n = 0;
    let mut phased = false;
    let mut cur: Option<usize> = None;
    let mut missing = false;
    for &c in gt {
        match c {
            b'0'..=b'9' => cur = Some(cur.unwrap_or(0) * 10 + (c - b'0') as usize),
            b'.' => missing = true,
            b'|' | b'/' => {
                phased = c == b'|';
                if n < 2 {
                    idx[n] = cur.unwrap_or(usize::MAX);
                }
                n += 1;
                cur = None;
            }
            _ => {}
        }
    }
    if n < 2 {
        idx[n] = cur.unwrap_or(usize::MAX);
    }
    n += 1;
    if missing {
        return 0;
    }
    let code = |i: usize| codes.get(i).copied().unwrap_or(osg::OTHER);
    if n == 1 {
        osg::encode(&[code(idx[0])], false, false)
    } else {
        osg::encode(&[code(idx[0]), code(idx[1])], phased, false)
    }
}

/// Scan one bgzipped VCF; returns (sample names, kept rows in file order).
pub fn scan(path: &Path, keep: Option<&HashSet<(String, u32)>>) -> (Vec<String>, Vec<SiteRow>) {
    let mut all = Vec::new();
    let names = scan_windows(path, keep, usize::MAX, |_, rows| all.extend(rows));
    (names, all)
}

/// Scan one bgzipped VCF a window of `window` batches at a time (each parsed in parallel),
/// handing `f` the rows of each window in file order. Memory stays at one window's rows.
pub fn scan_windows(
    path: &Path,
    keep: Option<&HashSet<(String, u32)>>,
    window: usize,
    mut f: impl FnMut(&[String], Vec<SiteRow>),
) -> Vec<String> {
    let file = File::open(path).expect("open vcf");
    let data = unsafe { memmap2::Mmap::map(&file).expect("mmap") };
    let blks = blocks(&data);
    // header: decompress blocks until the #CHROM line is complete
    let mut d = Decompressor::new();
    let mut head = Vec::new();
    let mut names = Vec::new();
    for &b in &blks {
        inflate(&mut d, &data, b, &mut head);
        if let Some(p) = memchr::memmem::find(&head, b"\n#CHROM") {
            if let Some(e) = memchr::memchr(b'\n', &head[p + 1..]) {
                let line = std::str::from_utf8(&head[p + 1..p + 1 + e]).unwrap();
                names = line.split('\t').skip(9).map(String::from).collect();
                break;
            }
        }
    }
    let n = names.len();
    let batches: Vec<usize> = (0..blks.len()).step_by(BATCH).collect();
    for win in batches.chunks(window.max(1)) {
        let rows: Vec<Vec<SiteRow>> = win
            .par_iter()
            .map(|&start| {
                let mut d = Decompressor::new();
                let end = (start + BATCH).min(blks.len());
                let mut buf = Vec::with_capacity(BATCH * 65536);
                for &b in &blks[start..end] {
                    inflate(&mut d, &data, b, &mut buf);
                }
                let own = buf.len();
                // Batch k parses every line that starts just after a newline in its own bytes
                // (batch 0 also the line at byte 0), reading into later blocks to finish the last.
                let mut next = end;
                loop {
                    let tail_start = memchr::memrchr(b'\n', &buf[..own]).map(|p| p + 1).unwrap_or(0);
                    if memchr::memchr(b'\n', &buf[tail_start..]).is_some() || next >= blks.len() {
                        break;
                    }
                    inflate(&mut d, &data, blks[next], &mut buf);
                    next += 1;
                }
                let mut at = if start == 0 { 0 } else { memchr::memchr(b'\n', &buf[..own]).map(|p| p + 1).unwrap_or(own + 1) };
                let mut out = Vec::new();
                while at <= own && at < buf.len() {
                    let e = memchr::memchr(b'\n', &buf[at..]).map(|p| at + p).unwrap_or(buf.len());
                    let line = &buf[at..e];
                    if !line.is_empty() && line[0] != b'#' {
                        if let Some(r) = parse_line(line, n, keep) {
                            out.push(r);
                        }
                    }
                    at = e + 1;
                }
                out
            })
            .collect();
        f(&names, rows.into_iter().flatten().collect());
    }
    names
}

/// Keep one row per position: the first biallelic SNV if there is one, else the first row.
pub fn dedup(rows: Vec<SiteRow>) -> Vec<SiteRow> {
    let mut out: Vec<SiteRow> = Vec::with_capacity(rows.len());
    for r in rows {
        if let Some(last) = out.last_mut() {
            if last.chrom == r.chrom && last.pos == r.pos {
                if !last.snp && r.snp {
                    *last = r;
                }
                continue;
            }
        }
        out.push(r);
    }
    out
}

pub fn write_out(dir: &Path, names: &[String], rows: &[SiteRow], append: bool) {
    std::fs::create_dir_all(dir).unwrap();
    let open = |name: &str| {
        BufWriter::new(std::fs::OpenOptions::new().create(true).append(append).write(true).truncate(!append).open(dir.join(name)).unwrap())
    };
    if !append {
        std::fs::write(dir.join("samples.txt"), names.join("\n") + "\n").unwrap();
    }
    let mut s = open("sites.tsv");
    let mut m = open("matrix.u8");
    for r in rows {
        writeln!(s, "{}\t{}\t{}\t{}\t{}\t{}", r.chrom, r.pos, r.reference, r.alt, r.a, r.b).unwrap();
        m.write_all(&r.row).unwrap();
    }
}
