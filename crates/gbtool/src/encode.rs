//! `gbtool encode`: a whole bgzipped VCF as one site-major genobits cohort file, streamed.
//!
//! Every record becomes a site (records at one position stay separate sites), in file order.
//! Allele A is the VCF reference and B the first alternate, as opensourcegenome codes them
//! (A/C/G/T, D/I for the shorter/longer allele of an indel, 7 for anything else). Calls on a
//! second or later alternate are kept exactly as exceptions. The site key is the record's index
//! in the VCF, so a site can be joined back to its full REF/ALT text. Every tile is decoded
//! again and compared with the calls it was made from before it is written.

use crate::vcf::{self, SiteRow};
use genobits::codec::Codec;
use genobits::file::{pack, Layout, Packed, SampleInfo, Writer, WriterOptions, CALLS};
use genobits::sites::{chrom_code, pack_alleles};
use genobits::{Reader, SiteTable, Tile};
use rayon::prelude::*;
use std::path::Path;
use std::time::Instant;

pub struct Stats {
    pub sites: usize,
    pub samples: usize,
    pub bytes: usize,
    pub multi_allelic: usize,
    pub same_code: usize,
    pub seconds: f64,
}

fn tile_cells(rows: &[SiteRow], n: usize) -> (Vec<u8>, Vec<u8>) {
    let mut cells = Vec::with_capacity(rows.len() * n);
    let mut ab = Vec::with_capacity(rows.len());
    for r in rows {
        cells.extend_from_slice(&r.row);
        let b = if r.b == r.a { 0 } else { r.b };
        ab.push(pack_alleles(r.a, b, true) & 63);
    }
    (cells, ab)
}

fn encode_tile(rows: &[SiteRow], n: usize, codec: Codec, level: i32) -> Packed {
    let (cells, ab) = tile_cells(rows, n);
    let t = Tile::encode(&cells, rows.len(), n, &ab, true);
    let back = t.decode(&ab, true);
    if back != cells {
        let first = rows.first().map(|r| format!("{}:{}", r.chrom, r.pos)).unwrap_or_default();
        panic!("tile starting at {first} does not decode to its calls");
    }
    pack(&t.to_bytes(), codec, level)
}

pub fn encode_vcf(vcf: &Path, out: &Path, tile_sites: usize, level: i32) -> Stats {
    let t0 = Instant::now();
    let codec = match std::env::var("GB_CODEC").as_deref() {
        Ok("zlib") => Codec::Zlib,
        _ => Codec::Zstd,
    };
    let mut sites = SiteTable { rsid: Some(Vec::new()), key: Some(Vec::new()), ..Default::default() };
    let mut w: Option<Writer> = None;
    let mut layer = 0u16;
    let mut pending: Vec<SiteRow> = Vec::new();
    let mut st = 0usize;
    let mut n = 0usize;
    let (mut multi, mut same) = (0usize, 0usize);
    let flush = |w: &mut Writer, layer: u16, pending: &mut Vec<SiteRow>, st: &mut usize, n: usize, all: bool| {
        let full = if all { pending.len() } else { pending.len() / tile_sites * tile_sites };
        if full == 0 {
            return;
        }
        let rest = pending.split_off(full);
        let packed: Vec<Packed> = pending.par_chunks(tile_sites).map(|c| encode_tile(c, n, codec, level)).collect();
        for p in &packed {
            w.put_packed(layer, *st, 0, p);
            *st += 1;
        }
        *pending = rest;
    };
    let names = vcf::scan_windows(vcf, None, 96, |names, rows| {
        if w.is_none() {
            n = names.len();
            let samples = names.iter().map(SampleInfo::new).collect();
            let opts = WriterOptions { layout: Layout::SiteMajor, tile_sites, tile_samples: n, codec, level, embed_sites: true };
            let mut wr = Writer::streaming(samples, opts).unwrap();
            layer = wr.add_layer("calls", CALLS);
            w = Some(wr);
        }
        for r in &rows {
            let key = sites.len() as u32;
            let b = if r.b == r.a { 0 } else { r.b };
            multi += r.alt.contains(',') as usize;
            same += (r.b == r.a) as usize;
            sites.push(chrom_code(&r.chrom), r.pos, r.a, b, true);
            sites.rsid.as_mut().unwrap().push(r.rsid);
            sites.key.as_mut().unwrap().push(key);
        }
        pending.extend(rows);
        flush(w.as_mut().unwrap(), layer, &mut pending, &mut st, n, false);
    });
    let mut w = w.expect("no records");
    flush(&mut w, layer, &mut pending, &mut st, n, true);
    let m = sites.len();
    let bytes = w.finish_with_sites(sites).unwrap();
    std::fs::write(out, &bytes).unwrap();
    // read it back: index, site table, and every tile's checksum through one person
    let r = Reader::new(&bytes[..]).unwrap();
    assert_eq!((r.n_sites, r.n_samples), (m, names.len()));
    let p = r.sample_bytes(0, names.len() / 2).unwrap();
    assert_eq!(p.len(), m);
    Stats { sites: m, samples: names.len(), bytes: bytes.len(), multi_allelic: multi, same_code: same, seconds: t0.elapsed().as_secs_f64() }
}
