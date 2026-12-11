//! Format measurements: what each candidate layout costs per person on real data.

use crate::data::{unphase, Cohort};
use genobits::codec::{compress, Codec};
use genobits::file::{build_tile, Layout, WriterOptions};
use genobits::tile::{self, Tile};
use genobits::{dose, osg};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::time::Instant;

pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E3779B97F4A7C15) | 1)
    }
    pub fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    pub fn f(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn z(c: Codec, lvl: i32, d: &[u8]) -> usize {
    compress(c, lvl, d).len()
}

/// 2 bits a site, four sites a byte, PLINK-style: 0 hom-A, 1 missing/other, 2 het, 3 hom-B.
fn two_bit(row: &[u8], ab: &[u8]) -> Vec<u8> {
    let t = Tile::encode(row, 1, row.len(), ab, false);
    let mut out = vec![0u8; row.len().div_ceil(4)];
    for s in 0..row.len() {
        let bits = t.cell_bits(0, s);
        let code = if bits & (1 << tile::MISS) != 0 {
            1
        } else if bits & (1 << tile::H2) != 0 {
            3
        } else if bits & (1 << tile::H1) != 0 {
            2
        } else {
            0
        };
        out[s / 4] |= code << (2 * (s % 4));
    }
    out
}

/// Per-person tiles of `ts` sites: summed payload size, raw and under each codec.
fn tiles_size(row: &[u8], ab: &[u8], ts: usize, codec: Codec, lvl: i32) -> usize {
    tiles_size_p(row, ab, ts, codec, lvl, true)
}

fn tiles_size_p(row: &[u8], ab: &[u8], ts: usize, codec: Codec, lvl: i32, pair: bool) -> usize {
    (0..row.len())
        .step_by(ts)
        .map(|s0| {
            let s1 = (s0 + ts).min(row.len());
            let mut t = Tile::encode(&row[s0..s1], 1, s1 - s0, &ab[s0..s1], false);
            t.pair = pair;
            z(codec, lvl, &t.to_bytes())
        })
        .sum()
}


pub fn per_person(c: &Cohort, k: usize) {
    let ab: Vec<u8> = c.sites.alleles.iter().map(|a| a & 63).collect();
    let m = c.m();
    let picks: Vec<usize> = (0..k).map(|i| i * c.n() / k).collect();
    let t = Instant::now();
    let rows: Vec<BTreeMap<&'static str, usize>> = picks
        .par_iter()
        .enumerate()
        .map(|(i, &p)| {
            let row = c.row(p);
            let urow: Vec<u8> = row.iter().map(|&b| unphase(b)).collect();
            let mut r = BTreeMap::new();
            let tb = two_bit(&urow, &ab);
            r.insert("a osg byte/site, unphased, zlib-6 (opensourcegenome today)", z(Codec::Zlib, 6, &urow));
            r.insert("b osg byte/site, unphased, zstd-3", z(Codec::Zstd, 3, &urow));
            r.insert("c osg byte/site, phased, zlib-6", z(Codec::Zlib, 6, row));
            r.insert("d 2-bit codes (PLINK .bed order), raw", tb.len());
            r.insert("e 2-bit codes, zlib-6", z(Codec::Zlib, 6, &tb));
            r.insert("f 2-bit codes, zstd-3", z(Codec::Zstd, 3, &tb));
            r.insert("g H1/H2 as two planes, unphased, 64k tiles, zlib-6", tiles_size_p(&urow, &ab, 1 << 16, Codec::Zlib, 6, false));
            r.insert("h H1/H2 as two planes, unphased, 64k tiles, zstd-3", tiles_size_p(&urow, &ab, 1 << 16, Codec::Zstd, 3, false));
            r.insert("i H1/H2 interleaved, unphased, 64k tiles, raw", tiles_size(&urow, &ab, 1 << 16, Codec::None, 0));
            r.insert("i2 H1/H2 interleaved, unphased, 64k tiles, zlib-6", tiles_size(&urow, &ab, 1 << 16, Codec::Zlib, 6));
            r.insert("i3 H1/H2 interleaved, unphased, 64k tiles, zstd-3", tiles_size(&urow, &ab, 1 << 16, Codec::Zstd, 3));
            r.insert("j H1/H2 as two planes, phased, 64k tiles, zstd-3", tiles_size_p(row, &ab, 1 << 16, Codec::Zstd, 3, false));
            r.insert("k H1/H2 interleaved, phased, 64k tiles, zlib-6", tiles_size(row, &ab, 1 << 16, Codec::Zlib, 6));
            r.insert("k2 H1/H2 interleaved, phased, 64k tiles, zstd-3", tiles_size(row, &ab, 1 << 16, Codec::Zstd, 3));
            r.insert("m H1/H2 interleaved, unphased, 4k tiles, zstd-3", tiles_size(&urow, &ab, 1 << 12, Codec::Zstd, 3));
            r.insert("n H1/H2 interleaved, unphased, 16k tiles, zstd-3", tiles_size(&urow, &ab, 1 << 14, Codec::Zstd, 3));
            r.insert("o H1/H2 interleaved, unphased, 256k tiles, zstd-3", tiles_size(&urow, &ab, 1 << 18, Codec::Zstd, 3));
            r.insert("p H1/H2 interleaved, unphased, one tile, zstd-3", tiles_size(&urow, &ab, m.div_ceil(64) * 64, Codec::Zstd, 3));
            if i < 16 {
                r.insert("q osg byte/site, unphased, zstd-19 (16 people)", z(Codec::Zstd, 19, &urow));
                r.insert("r H1/H2 interleaved, unphased, 64k tiles, zstd-19 (16 people)", tiles_size(&urow, &ab, 1 << 16, Codec::Zstd, 19));
                r.insert("s H1/H2 interleaved, unphased, 64k tiles, zlib-9 (16 people)", tiles_size(&urow, &ab, 1 << 16, Codec::Zlib, 9));
            }
            r
        })
        .collect();
    let mut sum: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
    for r in &rows {
        for (k, v) in r {
            let e = sum.entry(k).or_default();
            e.0 += v;
            e.1 += 1;
        }
    }
    let base = sum["a osg byte/site, unphased, zlib-6 (opensourcegenome today)"];
    let base = base.0 as f64 / base.1 as f64;
    println!("\n## Per person: {k} of {} people, {m} sites ({:.1}s)\n", c.n(), t.elapsed().as_secs_f64());
    println!("| variant | bytes/person | bits/site | vs osg zlib-6 |\n|---|---:|---:|---:|");
    for (k, (s, n)) in sum {
        let v = s as f64 / n as f64;
        println!("| {} | {:.0} | {:.3} | {:.1}x |", &k[2..], v, v * 8.0 / m as f64, base / v);
    }
}

/// Whole-cohort layouts: total bytes / people, for tiles of several shapes.
pub fn cohort_layouts(c: &Cohort) {
    println!("\n## Cohort layouts: {} people x {} sites, phased calls, zstd-3\n", c.n(), c.m());
    println!("| layout | tile (sites x samples) | total MB | bytes/person | encode s |\n|---|---|---:|---:|---:|");
    let shapes = [
        (Layout::SampleMajor, 1 << 16, 1, true),
        (Layout::SampleMajor, 1 << 16, 64, true),
        (Layout::SampleMajor, 1 << 14, c.n(), true),
        (Layout::SiteMajor, 1 << 12, c.n(), true),
        (Layout::SiteMajor, 1 << 12, c.n(), false),
        (Layout::SiteMajor, 1 << 14, c.n(), true),
        (Layout::SiteMajor, 1 << 16, 256, true),
    ];
    for (layout, ts, tp, pair) in shapes {
        let t = Instant::now();
        let opts = WriterOptions { layout, tile_sites: ts, tile_samples: tp, codec: Codec::Zstd, level: 3, embed_sites: false };
        let nst = c.m().div_ceil(ts);
        let nss = c.n().div_ceil(tp);
        let total: usize = (0..nst * nss)
            .into_par_iter()
            .map(|k| {
                let mut tl = build_tile(&c.sites, c.n(), &opts, k % nst, k / nst, &c.bytes, None, None);
                tl.pair = pair;
                z(Codec::Zstd, 3, &tl.to_bytes())
            })
            .sum();
        println!(
            "| {:?}{} | {} x {} | {:.1} | {:.0} | {:.1} |",
            layout, if pair { "" } else { ", H1/H2 as two planes" }, ts, tp, total as f64 / 1e6, total as f64 / c.n() as f64, t.elapsed().as_secs_f64()
        );
    }
}

/// Missing calls: as a plane inside the tile vs a run-length list beside it.
pub fn missing(c: &Cohort, k: usize) {
    let ab: Vec<u8> = c.sites.alleles.iter().map(|a| a & 63).collect();
    println!("\n## Missing calls: plane vs run-length list ({k} people, unphased, zstd-3, 64k tiles)\n");
    println!("| missingness injected | with MISS plane | without MISS + RLE list | RLE list alone |\n|---|---:|---:|---:|");
    for (rate, runs) in [(0.001, 0usize), (0.01, 0), (0.01, 20), (0.05, 0)] {
        let (mut a, mut b, mut l) = (0usize, 0usize, 0usize);
        for i in 0..k {
            let p = i * c.n() / k;
            let mut rng = Rng::new(p as u64 + 7);
            let mut row: Vec<u8> = c.row(p).iter().map(|&x| unphase(x)).collect();
            for x in row.iter_mut() {
                if rng.f() < rate {
                    *x = 0;
                }
            }
            for _ in 0..runs {
                let s = (rng.next() as usize) % row.len();
                let e = (s + 200 + (rng.next() as usize) % 2000).min(row.len());
                row[s..e].fill(0);
            }
            for s0 in (0..row.len()).step_by(1 << 16) {
                let s1 = (s0 + (1 << 16)).min(row.len());
                let mut t = Tile::encode(&row[s0..s1], 1, s1 - s0, &ab[s0..s1], false);
                a += z(Codec::Zstd, 3, &t.to_bytes());
                // run-length list: varint (gap, run) pairs
                let mut rle = Vec::new();
                let mut s = 0;
                let mut last = 0;
                while s < s1 - s0 {
                    if row[s0 + s] == 0 {
                        let st = s;
                        while s < s1 - s0 && row[s0 + s] == 0 {
                            s += 1;
                        }
                        for v in [st - last, s - st] {
                            let mut v = v as u64;
                            loop {
                                let byte = (v & 0x7f) as u8;
                                v >>= 7;
                                if v == 0 {
                                    rle.push(byte);
                                    break;
                                }
                                rle.push(byte | 0x80);
                            }
                        }
                        last = s;
                    } else {
                        s += 1;
                    }
                }
                t.planes[tile::MISS] = None;
                let tb = t.to_bytes();
                b += z(Codec::Zstd, 3, &[tb, rle.clone()].concat());
                l += z(Codec::Zstd, 3, &rle);
            }
        }
        println!(
            "| {:.1}% random{} | {:.0} | {:.0} | {:.0} |",
            rate * 100.0,
            if runs > 0 { format!(" + {runs} runs of 200-2200") } else { String::new() },
            a as f64 / k as f64,
            b as f64 / k as f64,
            l as f64 / k as f64
        );
    }
}

/// r² lost by quantising imputed dosages. Exact dosages are synthetic: at each site a
/// person's dosage is w·g + (1-w)·2f, g their real 1000G genotype (count of B), f the
/// site's B frequency, and w = q·c with q a per-site quality and c a per-person certainty.
pub fn dosage_r2(c: &Cohort, n_sites: usize) {
    let mut rng = Rng::new(42);
    let step = (c.m() / n_sites).max(1);
    let n = c.n();
    let mut res: Vec<(f64, f64, f64, f64, f64)> = Vec::new(); // maf, r2 q8, r2 q4, r2 truth exact, r2 truth q4
    let (mut b8, mut b4, mut b32) = (0usize, 0usize, 0usize);
    for s in (0..c.m()).step_by(step).take(n_sites) {
        let g: Vec<f32> = (0..n)
            .map(|p| {
                let b = c.bytes[p * c.m() + s];
                let (a1, a2) = osg::alleles(b);
                let bb = c.sites.b(s);
                (a1 == bb) as u8 as f32 + (a2 == bb) as u8 as f32
            })
            .collect();
        let f = g.iter().sum::<f32>() / (2 * n) as f32;
        if f == 0.0 || f == 1.0 {
            continue;
        }
        let q = 1.0 - 0.7 * rng.f().powi(3);
        let d: Vec<f32> = g
            .iter()
            .map(|&x| {
                let cert = 1.0 - 0.6 * rng.f().powi(4);
                let w = (q * cert) as f32;
                w * x + (1.0 - w) * 2.0 * f
            })
            .collect();
        let d8 = dose::unpack8(&dose::pack8(&d));
        let p4 = dose::pack4(&d);
        let d4 = dose::unpack4(&p4, d.len());
        b8 += z(Codec::Zstd, 3, &dose::pack8(&d));
        b4 += z(Codec::Zstd, 3, &p4);
        b32 += z(Codec::Zstd, 3, &d.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>());
        let maf = f.min(1.0 - f) as f64;
        res.push((maf, dose::r2(&d, &d8), dose::r2(&d, &d4), dose::r2(&g, &d), dose::r2(&g, &d4)));
    }
    println!("\n## Dosage quantisation (synthetic dosages over {} 1000G sites x {n} people)\n", res.len());
    println!("| MAF bin | sites | 1 - r²(exact, 8-bit) | 1 - r²(exact, 4-bit) | r²(truth, exact) | r²(truth, 4-bit) |\n|---|---:|---:|---:|---:|---:|");
    for (lo, hi) in [(0.0, 0.01), (0.01, 0.05), (0.05, 0.2), (0.2, 0.51)] {
        let v: Vec<_> = res.iter().filter(|r| r.0 >= lo && r.0 < hi).collect();
        if v.is_empty() {
            continue;
        }
        let mean = |f: &dyn Fn(&&(f64, f64, f64, f64, f64)) -> f64| v.iter().map(f).sum::<f64>() / v.len() as f64;
        println!(
            "| {lo}-{hi} | {} | {:.2e} | {:.2e} | {:.4} | {:.4} |",
            v.len(),
            mean(&|r| 1.0 - r.1),
            mean(&|r| 1.0 - r.2),
            mean(&|r| r.3),
            mean(&|r| r.4)
        );
    }
    let k = res.len().max(1) * n;
    println!(
        "\nzstd-3 size per dosage: f32 {:.2} bytes, 8-bit {:.2} bytes, 4-bit {:.2} bytes",
        b32 as f64 / k as f64,
        b8 as f64 / k as f64,
        b4 as f64 / k as f64
    );
}
