//! The README benchmark: size per person, decode time and all-pairs IBS, against
//! opensourcegenome's zlib'd byte arrays.

use crate::data::{unphase, Cohort};
use genobits::codec::{self, Codec};
use genobits::file::{Layout, Reader, SampleInfo, Writer, WriterOptions, CALLS};
use genobits::ops::{self, Bits, Ibs};
use genobits::osg;
use rayon::prelude::*;
use std::path::Path;
use std::time::Instant;

fn person_file(c: &Cohort, cells: &[u8], name: &str, codec: Codec, level: i32) -> Vec<u8> {
    let o = WriterOptions { layout: Layout::SampleMajor, tile_sites: 1 << 16, tile_samples: 1, codec, level, embed_sites: false };
    let mut w = Writer::new(c.sites.clone(), vec![SampleInfo::new(name)], o).unwrap();
    let l = w.add_layer("calls", CALLS);
    w.write_layer(l, cells, None, None);
    w.finish()
}

/// IBS state of two opensourcegenome bytes: shared alleles 0/1/2, 3 = not comparable.
fn byte_lut() -> Vec<u8> {
    let mut t = vec![3u8; 65536];
    for i in 0..256usize {
        for j in 0..256usize {
            let (x, y) = (i as u8 & osg::GENO_MASK, j as u8 & osg::GENO_MASK);
            let (a1, a2) = osg::alleles(x);
            let (b1, b2) = osg::alleles(y);
            if a1 == 0 || b1 == 0 {
                continue;
            }
            let a = [a1, if a2 == 0 { a1 } else { a2 }];
            let mut b = vec![b1, if b2 == 0 { b1 } else { b2 }];
            let mut shared = 0;
            for v in a {
                if let Some(k) = b.iter().position(|&w| w == v) {
                    b.remove(k);
                    shared += 1;
                }
            }
            t[(i << 8) | j] = shared;
        }
    }
    t
}

fn par_blocks(n: usize, f: &(dyn Fn(usize) -> Vec<(usize, Ibs)> + Sync)) -> Vec<Vec<(usize, Ibs)>> {
    (0..n).into_par_iter().map(f).collect()
}

fn ms(t: Instant) -> f64 {
    t.elapsed().as_secs_f64() * 1e3
}

pub fn run(c: &Cohort, label: &str, out: Option<&Path>) {
    let n = c.n();
    let m = c.m();
    let threads = rayon::current_num_threads();
    println!("\n## {label}: {n} people x {m} sites\n");
    let phased_share = c.bytes.par_chunks(1 << 20).map(|ch| ch.iter().filter(|&&b| b & osg::PHASED != 0).count()).sum::<usize>() as f64
        / c.bytes.len() as f64;
    let missing_share = c.bytes.par_chunks(1 << 20).map(|ch| ch.iter().filter(|&&b| b == 0).count()).sum::<usize>() as f64 / c.bytes.len() as f64;
    println!("calls phased: {:.1}%, missing: {:.2}%\n", phased_share * 100.0, missing_share * 100.0);

    // ---- size per person, every person
    let t = Instant::now();
    let sizes: Vec<[usize; 6]> = (0..n)
        .into_par_iter()
        .map(|p| {
            let row = c.row(p);
            let urow: Vec<u8> = row.iter().map(|&b| unphase(b)).collect();
            [
                codec::compress(Codec::Zlib, 6, row).len(),
                person_file(c, row, "x", Codec::Zstd, 3).len(),
                person_file(c, row, "x", Codec::Zlib, 6).len(),
                codec::compress(Codec::Zlib, 6, &urow).len(),
                person_file(c, &urow, "x", Codec::Zstd, 3).len(),
                person_file(c, &urow, "x", Codec::Zlib, 6).len(),
            ]
        })
        .collect();
    let size_s = t.elapsed().as_secs_f64();
    let mean = |k: usize| sizes.iter().map(|s| s[k]).sum::<usize>() as f64 / n as f64;
    let st_file = Writer::new(c.sites.clone(), vec![], WriterOptions::default()).unwrap().finish();
    let t = Instant::now();
    let opts = WriterOptions { layout: Layout::SiteMajor, tile_sites: 4096, tile_samples: n, codec: Codec::Zstd, level: 3, embed_sites: true };
    let nst = m.div_ceil(4096);
    let packed: Vec<_> = (0..nst)
        .into_par_iter()
        .map(|st| genobits::file::pack(&genobits::file::build_tile(&c.sites, n, &opts, st, 0, &c.bytes, None, None).to_bytes(), Codec::Zstd, 3))
        .collect();
    let mut w = Writer::new(c.sites.clone(), c.names.iter().map(SampleInfo::new).collect(), opts).unwrap();
    let l = w.add_layer("calls", CALLS);
    for (st, p) in packed.iter().enumerate() {
        w.put_packed(l, st, 0, p);
    }
    let cohort = w.finish();
    let cohort_s = t.elapsed().as_secs_f64();

    println!("### Size per person (mean over all {n} people)\n");
    println!("| form | calls as stored | bytes/person | bits/site | vs opensourcegenome |\n|---|---|---:|---:|---:|");
    let base = mean(0);
    let ubase = mean(3);
    let line = |form: &str, calls: &str, v: f64, b: f64| println!("| {form} | {calls} | {v:.0} | {:.3} | {:.2}x |", v * 8.0 / m as f64, b / v);
    line("opensourcegenome byte/site, zlib-6", "as in source", base, base);
    line("genobits per-person file, zstd-3", "as in source", mean(1), base);
    line("genobits per-person file, zlib-6", "as in source", mean(2), base);
    if phased_share > 0.0 {
        line("opensourcegenome byte/site, zlib-6", "phase dropped", ubase, ubase);
        line("genobits per-person file, zstd-3", "phase dropped", mean(4), ubase);
        line("genobits per-person file, zlib-6", "phase dropped", mean(5), ubase);
    }
    line(&format!("genobits cohort file, site-major 4096 x {n}, zstd-3"), "as in source", cohort.len() as f64 / n as f64, base);
    println!(
        "\nShared site table: {} bytes once ({:.2} bytes/site), not counted per person. Writing all per-person forms took {size_s:.1}s, the cohort file {cohort_s:.1}s ({threads} threads).\n",
        st_file.len(),
        st_file.len() as f64 / m as f64
    );

    // ---- decode time, one thread
    let k = n.min(200);
    let osgz: Vec<Vec<u8>> = (0..k).into_par_iter().map(|p| codec::compress(Codec::Zlib, 6, c.row(p))).collect();
    let files: Vec<Vec<u8>> = (0..k).into_par_iter().map(|p| person_file(c, c.row(p), &c.names[p], Codec::Zstd, 3)).collect();
    let files_z: Vec<Vec<u8>> = (0..k).into_par_iter().map(|p| person_file(c, c.row(p), &c.names[p], Codec::Zlib, 6)).collect();
    let t = Instant::now();
    for z in &osgz {
        std::hint::black_box(codec::decompress(Codec::Zlib, z, m).unwrap());
    }
    let osg_ms = ms(t) / k as f64;
    fn reader<'a>(f: &'a [u8], c: &Cohort) -> Reader<&'a [u8]> {
        let mut r = Reader::new(f).unwrap();
        r.attach_sites(c.sites.clone()).unwrap();
        r
    }
    let readers: Vec<_> = files.iter().map(|f| reader(f, c)).collect();
    let readers_z: Vec<_> = files_z.iter().map(|f| reader(f, c)).collect();
    let t = Instant::now();
    for r in &readers {
        std::hint::black_box(r.sample_bytes(0, 0).unwrap());
    }
    let gb_bytes_ms = ms(t) / k as f64;
    let t = Instant::now();
    for r in &readers {
        std::hint::black_box(r.sample_bits(0, 0).unwrap());
    }
    let gb_bits_ms = ms(t) / k as f64;
    let t = Instant::now();
    for r in &readers_z {
        std::hint::black_box(r.sample_bits(0, 0).unwrap());
    }
    let gb_bits_z_ms = ms(t) / k as f64;
    let t = Instant::now();
    let osg_to_bits: Vec<Bits> = osgz.iter().map(|z| Bits::from_bytes(&codec::decompress(Codec::Zlib, z, m).unwrap(), &c.sites)).collect();
    let osg_bits_ms = ms(t) / k as f64;
    let cr = Reader::new(&cohort[..]).unwrap();
    let t = Instant::now();
    let all = cr.all_bits(0).unwrap();
    let cohort_bits_ms = ms(t);
    assert_eq!(all[k - 1], osg_to_bits[k - 1]);
    println!("### Decode time per person (one thread, mean of {k})\n");
    println!("| step | ms/person |\n|---|---:|");
    println!("| opensourcegenome: zlib-decompress the byte array | {osg_ms:.2} |");
    println!("| opensourcegenome bytes -> word planes (zlib + encode) | {osg_bits_ms:.2} |");
    println!("| genobits zstd-3 file -> opensourcegenome bytes | {gb_bytes_ms:.2} |");
    println!("| genobits zstd-3 file -> word planes | {gb_bits_ms:.2} |");
    println!("| genobits zlib-6 file -> word planes | {gb_bits_z_ms:.2} |");
    println!("| genobits cohort file -> word planes, all {n} people (bit transposes) | {:.2} (total {:.0} ms) |", cohort_bits_ms / n as f64, cohort_bits_ms);

    // ---- all pairs
    let t = Instant::now();
    let pairs = ops::ibs_all_pairs(&all, Some(&par_blocks));
    let ibs_s = t.elapsed().as_secs_f64();
    let n_pairs = pairs.len();
    let close = pairs.iter().filter(|r| r.king() > 0.177).count();
    // byte baseline on the first k people
    let lut = byte_lut();
    let rows: Vec<&[u8]> = (0..k).map(|p| c.row(p)).collect();
    let t = Instant::now();
    let base_pairs: Vec<[u64; 4]> = (0..k)
        .into_par_iter()
        .flat_map(|i| {
            let rows = &rows;
            let lut = &lut;
            (i + 1..k)
                .map(move |j| {
                    let mut cnt = [0u64; 4];
                    for (&a, &b) in rows[i].iter().zip(rows[j]) {
                        cnt[lut[((a as usize) << 8) | b as usize] as usize] += 1;
                    }
                    cnt
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let base_s = t.elapsed().as_secs_f64();
    let base_per_pair = base_s / base_pairs.len() as f64;
    let t = Instant::now();
    let sub = ops::ibs_all_pairs(&all[..k], Some(&par_blocks));
    let sub_s = t.elapsed().as_secs_f64();
    // the two agree where both see a plain biallelic call
    let agree = {
        let r = sub[ops::pair_index(0, 1, k)];
        let b = base_pairs[0];
        (r.ibs0, r.ibs2, b[0], b[2])
    };
    println!("\n### All-pairs IBS ({threads} threads)\n");
    println!("| method | pairs | time | per pair |\n|---|---:|---:|---:|");
    println!("| genobits planes, IBS0/1/2 + het counts (KING) | {n_pairs} | {ibs_s:.2} s | {:.1} µs |", ibs_s / n_pairs as f64 * 1e6);
    println!("| genobits planes, first {k} people | {} | {sub_s:.3} s | {:.1} µs |", sub.len(), sub_s / sub.len() as f64 * 1e6);
    println!("| byte/site lookup table, first {k} people | {} | {base_s:.2} s | {:.1} µs |", base_pairs.len(), base_per_pair * 1e6);
    println!("| byte/site lookup table, all pairs (extrapolated) | {n_pairs} | {:.0} s | |", base_per_pair * n_pairs as f64);
    println!("\nPairs with KING kinship > 0.177 (first degree or closer): {close}. Pair (0,1) IBS0/IBS2: planes {}/{}, bytes {}/{} (bytes also count third-allele calls the planes leave out).", agree.0, agree.1, agree.2, agree.3);

    if let Some(dir) = out {
        std::fs::create_dir_all(dir.join("people")).unwrap();
        std::fs::write(dir.join("cohort.gb"), &cohort).unwrap();
        std::fs::write(dir.join("sites.gb"), &st_file).unwrap();
        for p in 0..k {
            std::fs::write(dir.join(format!("people/{p:05}.gb")), &files[p]).unwrap();
            std::fs::write(dir.join(format!("people/{p:05}.gb.zlib")), &files_z[p]).unwrap();
            std::fs::write(dir.join(format!("people/{p:05}.osgz")), &osgz[p]).unwrap();
        }
    }
}
