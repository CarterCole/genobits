//! `gbtool pgcopy`: a cohort as PostgreSQL COPY files for postgres/schema.sql.
//!
//! Sites are put in genomic order and cut into tiles of at most `tile_sites` sites that never
//! cross a chromosome. Each person's calls in a tile become bit strings (hom_a, het, hom_b,
//! and hap1/phased/hemi/imputed where the person has any), written as hex `bit varying`
//! literals whose leftmost bit is the tile's first site. Exceptions go to their own file as
//! opensourcegenome bytes. Every site also gets one row of bits across people.

use crate::data::Cohort;
use genobits::tile::{HEMI, H1, H2, IMPUTED, MISS, PHASED};
use genobits::{Reader, Tile};
use rayon::prelude::*;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

const HEX: &[u8; 16] = b"0123456789abcdef";
/// Nibble with its 4 bits reversed: genobits counts bits from the least significant end,
/// `bit varying` from the most significant.
const REV4: [usize; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

fn hex(words: &[u64], out: &mut String) {
    out.push('x');
    for w in words {
        for t in 0..16 {
            out.push(HEX[REV4[((w >> (4 * t)) & 15) as usize]] as char);
        }
    }
}

fn row<'a>(t: &'a Tile, plane: usize, r: usize, w: usize) -> Option<&'a [u64]> {
    t.planes[plane].as_deref().map(|p| &p[r * w..(r + 1) * w])
}

/// Bits of a row of a tile: (hom_a, het, hom_b, hap1, phased, hemi, imputed). Hemizygous
/// calls count as homozygous; exceptions and no-calls are in none of the first three.
#[allow(clippy::type_complexity)]
fn planes(t: &Tile, r: usize) -> (Vec<u64>, Vec<u64>, Vec<u64>, Option<Vec<u64>>, Option<Vec<u64>>, Option<Vec<u64>>, Option<Vec<u64>>) {
    let w = t.cols.div_ceil(64);
    let zero = vec![0u64; w];
    let h1 = row(t, H1, r, w).unwrap_or(&zero);
    let h2 = row(t, H2, r, w).unwrap_or(&zero);
    let miss = row(t, MISS, r, w).unwrap_or(&zero);
    let mut called = vec![!0u64; w];
    if t.cols % 64 != 0 {
        called[w - 1] = (1u64 << (t.cols % 64)) - 1;
    }
    for i in 0..w {
        called[i] &= !miss[i];
    }
    let hom_a: Vec<u64> = (0..w).map(|i| !(h1[i] | h2[i]) & called[i]).collect();
    let het: Vec<u64> = (0..w).map(|i| (h1[i] ^ h2[i]) & called[i]).collect();
    let hom_b: Vec<u64> = (0..w).map(|i| h1[i] & h2[i] & called[i]).collect();
    let nz = |p: usize| row(t, p, r, w).filter(|v| v.iter().any(|&x| x != 0)).map(<[u64]>::to_vec);
    let phased = nz(PHASED);
    let hap1 = phased.as_ref().map(|ph| (0..w).map(|i| h1[i] & ph[i]).collect());
    (hom_a, het, hom_b, hap1, phased, nz(HEMI), nz(IMPUTED))
}

fn opt(v: &Option<Vec<u64>>, out: &mut String) {
    match v {
        Some(v) => hex(v, out),
        None => out.push_str("\\N"),
    }
}

pub fn load_source(src: &Path) -> Cohort {
    if src.is_dir() {
        return crate::data::load(src, None);
    }
    let data = std::fs::read(src).expect("read genobits file");
    let r = Reader::new(&data[..]).expect("genobits file");
    let sites = r.sites().expect("site table").clone();
    let m = sites.len();
    let rows = r.range_bytes(0, 0, m).expect("calls");
    let mut bytes = Vec::with_capacity(rows.len() * m);
    for p in rows {
        bytes.extend_from_slice(&p);
    }
    Cohort { names: r.samples.iter().map(|s| s.name.clone()).collect(), sites, bytes }
}

pub fn write(c: &Cohort, cohort: u16, name: &str, source: &str, out: &Path, tile_sites: usize) {
    std::fs::create_dir_all(out).unwrap();
    let (n, m) = (c.n(), c.m());
    let s = &c.sites;
    let order_key = |i: usize| (if s.chrom[i] == 0 { 255 } else { s.chrom[i] }, s.pos[i], i);
    let mut order: Vec<usize> = (0..m).collect();
    order.par_sort_unstable_by_key(|&i| order_key(i));
    // tiles: runs of one chromosome, at most tile_sites long
    let mut tiles: Vec<(usize, usize)> = Vec::new(); // (first genomic idx, len)
    let mut start = 0;
    for k in 1..=m {
        if k == m || s.chrom[order[k]] != s.chrom[order[start]] || k - start == tile_sites {
            tiles.push((start, k - start));
            start = k;
        }
    }
    let open = |f: &str| BufWriter::with_capacity(1 << 22, File::create(out.join(f)).unwrap());
    std::fs::write(out.join("cohort.tsv"), format!("{cohort}\t{name}\t{n}\t{m}\t{tile_sites}\t{source}\n")).unwrap();
    let mut f = open("samples.tsv");
    for (i, nm) in c.names.iter().enumerate() {
        writeln!(f, "{cohort}\t{i}\t{nm}\t0").unwrap();
    }
    drop(f);
    let mut f = open("sites.tsv");
    let mut ti = open("tileinfo.tsv");
    for (t, &(first, len)) in tiles.iter().enumerate() {
        let (p0, p1) = (s.pos[order[first]], s.pos[order[first + len - 1]]);
        writeln!(ti, "{cohort}\t{t}\t{}\t[{p0},{p1}]\t{first}\t{len}", s.chrom[order[first]]).unwrap();
        for k in 0..len {
            let i = order[first + k];
            let rs = s.rsid.as_ref().map_or(0, |r| r[i]);
            let key = s.key.as_ref().map_or(i as u64, |r| r[i] as u64);
            let rs = if rs > i32::MAX as u32 { 0 } else { rs };
            writeln!(f, "{cohort}\t{}\t{}\t{}\t{rs}\t{}\t{}\t{}\t{key}\t{t}\t{k}",
                     first + k, s.chrom[i], s.pos[i], s.a(i), s.b(i), if s.a_is_ref(i) { "t" } else { "f" }).unwrap();
        }
    }
    drop((f, ti));
    let mut ft = open("tiles.tsv");
    let mut fe = open("exceptions.tsv");
    let mut fc = open("sitecalls.tsv");
    for chunk in tiles.iter().enumerate().collect::<Vec<_>>().chunks(16) {
        let parts: Vec<(String, String, String)> = chunk
            .par_iter()
            .map(|&(t, &(first, len))| {
                let ab: Vec<u8> = (0..len).map(|k| s.alleles[order[first + k]] & 63).collect();
                // people x sites, then sites x people
                let mut pm = vec![0u8; n * len];
                for p in 0..n {
                    let rowb = c.row(p);
                    for k in 0..len {
                        pm[p * len + k] = rowb[order[first + k]];
                    }
                }
                let mut sm = vec![0u8; n * len];
                for p in 0..n {
                    for k in 0..len {
                        sm[k * n + p] = pm[p * len + k];
                    }
                }
                let tp = Tile::encode(&pm, n, len, &ab, false);
                let ts = Tile::encode(&sm, len, n, &ab, true);
                let (mut a, mut e, mut sc) = (String::new(), String::new(), String::new());
                for p in 0..n {
                    let (x, y, cl, h, ph, hm, im) = planes(&tp, p);
                    write!(a, "{cohort}\t{p}\t{t}\t").unwrap();
                    hex(&x, &mut a);
                    a.push('\t');
                    hex(&y, &mut a);
                    a.push('\t');
                    hex(&cl, &mut a);
                    for v in [&h, &ph, &hm, &im] {
                        a.push('\t');
                        opt(v, &mut a);
                    }
                    a.push('\n');
                }
                for &(cell, byte) in &tp.exceptions {
                    let (p, k) = (cell as usize / len, cell as usize % len);
                    writeln!(e, "{cohort}\t{p}\t{}\t{byte}", first + k).unwrap();
                }
                for k in 0..len {
                    let (x, y, cl, ..) = planes(&ts, k);
                    write!(sc, "{cohort}\t{}\t", first + k).unwrap();
                    hex(&x, &mut sc);
                    sc.push('\t');
                    hex(&y, &mut sc);
                    sc.push('\t');
                    hex(&cl, &mut sc);
                    sc.push('\n');
                }
                (a, e, sc)
            })
            .collect();
        for (a, e, sc) in parts {
            ft.write_all(a.as_bytes()).unwrap();
            fe.write_all(e.as_bytes()).unwrap();
            fc.write_all(sc.as_bytes()).unwrap();
        }
    }
    eprintln!("{name}: {n} people, {m} sites, {} tiles -> {}", tiles.len(), out.display());
}
