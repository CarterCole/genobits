use genobits::codec::Codec;
use genobits::file::{Layout, Reader, Writer, WriterOptions, CALLS, IMPUTED};
use genobits::ops::{self, Bits};
use genobits::sites::SiteTable;
use genobits::synth;
use genobits::{osg, Error};

fn opts(layout: Layout, ts: usize, tp: usize, codec: Codec) -> WriterOptions {
    WriterOptions { layout, tile_sites: ts, tile_samples: tp, codec, level: 3, embed_sites: true }
}

fn write(c: &synth::Cohort, o: WriterOptions) -> Vec<u8> {
    let mut w = Writer::new(c.sites.clone(), c.samples.clone(), o).unwrap();
    let l = w.add_layer("calls", CALLS);
    w.write_layer(l, &c.cells, None, None);
    w.finish()
}

fn row(c: &synth::Cohort, p: usize) -> &[u8] {
    let m = c.sites.len();
    &c.cells[p * m..(p + 1) * m]
}

#[test]
fn synthetic_cohort_has_every_case() {
    let c = synth::cohort(40, 5000, 1);
    let has = |f: &dyn Fn(u8) -> bool| c.cells.iter().any(|&b| f(b));
    assert!(has(&|b| b & osg::PHASED != 0), "phased");
    assert!(has(&|b| b & osg::IMPUTED != 0), "imputed");
    assert!(has(&|b| b != 0 && b & 7 == 0), "hemizygous");
    assert!(has(&|b| matches!(osg::alleles(b), (5, _) | (_, 5) | (6, _) | (_, 6))), "indel codes");
    assert!(has(&|b| b == 0), "missing");
    assert!(c.third.iter().any(|&t| t != 0), "multi-allelic");
    assert!((0..c.sites.len()).any(|s| !c.sites.a_is_ref(s)), "no known reference");
    assert!(c.sites.chrom.contains(&genobits::sites::CHROM_Y) && c.sites.chrom.contains(&genobits::sites::CHROM_MT));
}

#[test]
fn every_layout_and_codec_round_trips() {
    let c = synth::cohort(70, 3000, 2);
    for layout in [Layout::SampleMajor, Layout::SiteMajor] {
        for (ts, tp) in [(64, 1), (1024, 7), (65536, 64), (128, 70)] {
            for codec in [Codec::None, Codec::Zlib, Codec::Zstd] {
                let f = write(&c, opts(layout, ts, tp, codec));
                let r = Reader::new(&f[..]).unwrap();
                assert_eq!(r.sites().unwrap(), &c.sites);
                assert_eq!(r.samples, c.samples);
                for p in [0, 1, 3, 33, 69] {
                    assert_eq!(r.sample_bytes(0, p).unwrap(), row(&c, p), "{layout:?} {ts}x{tp} {codec:?} sample {p}");
                }
                let all = r.all_bits(0).unwrap();
                for p in [0, 5, 69] {
                    assert_eq!(all[p], Bits::from_bytes(row(&c, p), &c.sites), "bits {layout:?} {ts}x{tp} sample {p}");
                    assert_eq!(r.sample_bits(0, p).unwrap(), all[p]);
                }
                let block = r.range_bytes(0, 1000, 2100).unwrap();
                for p in 0..70 {
                    assert_eq!(block[p], &row(&c, p)[1000..2100]);
                }
            }
        }
    }
}

#[test]
fn region_reads_only_its_sites() {
    let c = synth::cohort(5, 20_000, 3);
    let f = write(&c, opts(Layout::SampleMajor, 4096, 1, Codec::Zstd));
    let r = Reader::new(&f[..]).unwrap();
    let (s0, s1) = (c.sites.pos[7000], c.sites.pos[7300]);
    let chrom = c.sites.chrom[7000];
    let (idx, rows) = r.region(0, chrom, s0, s1).unwrap();
    assert!(!idx.is_empty());
    for (p, got) in rows.iter().enumerate() {
        let want: Vec<u8> = idx.iter().map(|&i| row(&c, p)[i as usize]).collect();
        assert_eq!(got, &want);
    }
}

#[test]
fn shared_site_table_is_checked_by_hash() {
    let c = synth::cohort(3, 2000, 4);
    let mut o = opts(Layout::SampleMajor, 1024, 1, Codec::Zlib);
    o.embed_sites = false;
    let f = write(&c, o);
    let embedded = write(&c, opts(Layout::SampleMajor, 1024, 1, Codec::Zlib));
    assert!(f.len() < embedded.len());
    let mut r = Reader::new(&f[..]).unwrap();
    assert!(r.sample_bytes(0, 0).is_err(), "no site table yet");
    let mut other = c.sites.clone();
    other.pos[10] += 1;
    assert!(r.attach_sites(other).is_err());
    r.attach_sites(c.sites.clone()).unwrap();
    assert_eq!(r.sample_bytes(0, 2).unwrap(), row(&c, 2));
    // a standalone site table file: no samples, sites embedded
    let st = Writer::new(c.sites.clone(), vec![], opts(Layout::SampleMajor, 1024, 1, Codec::Zstd)).unwrap().finish();
    assert_eq!(Reader::new(&st[..]).unwrap().sites().unwrap(), &c.sites);
}

#[test]
fn site_table_with_keys_round_trips() {
    let mut t = SiteTable::default();
    for i in 0..100u32 {
        t.push((i % 26 + 1) as u8, i * 10, 1, 3, i % 2 == 0);
    }
    t.key = Some((0..100).rev().collect());
    assert_eq!(SiteTable::from_bytes(&t.to_bytes()).unwrap(), t);
    let mut u = t.clone();
    u.key.as_mut().unwrap()[0] = 7;
    assert_ne!(t.hash(), u.hash());
}

#[test]
fn imputed_layer_dosages_within_quantisation_error() {
    let c = synth::cohort(12, 3000, 5);
    let (d, p) = synth::dosages(&c, 9);
    for (four, tol) in [(false, 0.5 / 127.0), (true, 0.5 / 7.0)] {
        for layout in [Layout::SampleMajor, Layout::SiteMajor] {
            let mut w = Writer::new(c.sites.clone(), c.samples.clone(), opts(layout, 1024, 5, Codec::Zstd)).unwrap();
            let calls = w.add_layer("calls", CALLS);
            let imp = w.add_layer("imputed:beagle", IMPUTED);
            w.write_layer(calls, &c.cells, None, None);
            w.write_layer(imp, &c.cells, Some((&d, four)), Some(&p));
            let f = w.finish();
            let r = Reader::new(&f[..]).unwrap();
            assert_eq!(r.layer("imputed:beagle"), Some(1));
            let m = c.sites.len();
            for s in [0, 4, 11] {
                let (got, prob) = r.sample_dosage(imp, s).unwrap();
                let prob = prob.unwrap();
                for k in 0..m {
                    let want = d[s * m + k];
                    if want.is_nan() {
                        assert!(got[k].is_nan());
                    } else {
                        assert!((got[k] - want).abs() <= tol + 1e-6, "{four} {k} {} {want}", got[k]);
                        assert!((prob[k] - p[s * m + k]).abs() <= 0.5 / 255.0 + 1e-6);
                    }
                }
                assert_eq!(r.sample_bytes(imp, s).unwrap(), row(&c, s));
            }
        }
    }
}

/// B-allele count of a byte at a site, the slow way; None if not a plain call against A/B.
fn naive_count(b: u8, s: usize, t: &SiteTable) -> Option<u8> {
    if b == 0 {
        return None;
    }
    let (x, y) = osg::alleles(b);
    let (a, bb) = (t.a(s), t.b(s));
    let one = |v: u8| if v == a { Some(0) } else if v == bb { Some(1) } else { None };
    if x == 0 {
        return None;
    }
    if y == 0 {
        return one(x).map(|v| 2 * v);
    }
    // non-canonical bytes are exceptions: compare via the tile codec's own verdict
    Some(one(x)? + one(y)?)
}

#[test]
fn word_operations_match_naive_counts() {
    let c = synth::cohort(9, 4000, 6);
    let bits: Vec<Bits> = (0..9).map(|p| Bits::from_bytes(row(&c, p), &c.sites)).collect();
    // exception cells are uncalled in the planes; find them through a tile
    let ab: Vec<u8> = c.sites.alleles.iter().map(|a| a & 63).collect();
    let exc: Vec<std::collections::HashSet<u32>> = (0..9)
        .map(|p| genobits::Tile::encode(row(&c, p), 1, c.sites.len(), &ab, false).exceptions.iter().map(|e| e.0).collect())
        .collect();
    let g = |p: usize, s: usize| if exc[p].contains(&(s as u32)) { None } else { naive_count(row(&c, p)[s], s, &c.sites) };
    for i in 0..9 {
        for j in i + 1..9 {
            let mut want = ops::Ibs::default();
            for s in 0..c.sites.len() {
                let (Some(x), Some(y)) = (g(i, s), g(j, s)) else { continue };
                want.called += 1;
                match x.abs_diff(y) {
                    2 => want.ibs0 += 1,
                    0 => want.ibs2 += 1,
                    _ => {}
                }
                want.het_i += (x == 1) as u64;
                want.het_j += (y == 1) as u64;
                want.het_het += (x == 1 && y == 1) as u64;
            }
            assert_eq!(ops::ibs(&bits[i], &bits[j]), want, "pair {i} {j}");
            let opp: Vec<u32> = (0..c.sites.len())
                .filter(|&s| matches!((g(i, s), g(j, s)), (Some(x), Some(y)) if x.abs_diff(y) == 2))
                .map(|s| s as u32)
                .collect();
            assert_eq!(ops::ibs0_sites(&bits[i], &bits[j]), opp);
        }
    }
    let all = ops::ibs_all_pairs(&bits, None);
    for i in 0..9 {
        for j in i + 1..9 {
            assert_eq!(all[ops::pair_index(i, j, 9)], ops::ibs(&bits[i], &bits[j]));
        }
    }
    // Mendel
    let (mut errs, mut checked) = (0, 0);
    for s in 0..c.sites.len() {
        let (Some(k), Some(m), Some(f)) = (g(0, s), g(1, s), g(2, s)) else { continue };
        checked += 1;
        let ok = [(0, 0), (0, 1), (1, 0), (1, 1)].iter().any(|&(hm, hf)| {
            let from_m = if m == 2 { 1 } else if m == 0 { 0 } else { hm };
            let from_f = if f == 2 { 1 } else if f == 0 { 0 } else { hf };
            from_m + from_f == k
        });
        errs += (!ok) as u64;
    }
    assert_eq!(ops::mendel(&bits[0], &bits[1], &bits[2]), (errs, checked));
    // dosage sum
    let (sum, called): (u64, u64) = (0..c.sites.len()).filter_map(|s| g(4, s)).fold((0, 0), |(a, n), x| (a + x as u64, n + 1));
    assert_eq!(bits[4].dosage_sum(), (sum, called));
}

#[test]
fn identical_twins_and_trio_read_as_expected() {
    let c = synth::cohort(3, 20_000, 7);
    let a = Bits::from_bytes(row(&c, 0), &c.sites);
    let auto = ops::autosomal_mask(&c.sites);
    let a = a.restrict(&auto);
    let r = ops::ibs(&a, &a);
    assert_eq!(r.ibs0, 0);
    assert_eq!(r.ibs2, r.called);
    assert!((r.king() - 0.5).abs() < 1e-12);
    let b = Bits::from_bytes(row(&c, 1), &c.sites).restrict(&auto);
    let u = ops::ibs(&a, &b);
    assert!(u.king() < 0.1, "unrelated synthetic people: {}", u.king());
}

#[test]
fn transpose64_is_a_transpose() {
    let mut rng = synth::Rng::new(11);
    let mut a = [0u64; 64];
    for w in a.iter_mut() {
        *w = rng.next_u64();
    }
    let orig = a;
    ops::transpose64(&mut a);
    for i in 0..64 {
        for j in 0..64 {
            assert_eq!((a[i] >> j) & 1, (orig[j] >> i) & 1);
        }
    }
}

#[test]
fn damaged_files_are_refused() {
    let c = synth::cohort(2, 500, 8);
    let f = write(&c, opts(Layout::SampleMajor, 256, 1, Codec::Zlib));
    assert!(Reader::new(&f[..f.len() - 1]).is_err());
    let mut v = f.clone();
    v[8] = 99;
    assert!(matches!(Reader::new(&v[..]), Err(Error::Unsupported(_))));
    let mut v = f.clone();
    v[40] ^= 0xFF; // inside the first block
    let r = Reader::new(&v[..]);
    assert!(r.is_err() || r.unwrap().sample_bytes(0, 0).is_err());
    let mut v = f.clone();
    let n = v.len();
    v[n - 30] ^= 1; // inside the index
    assert!(Reader::new(&v[..]).is_err());
}

/// Files for the Python side to read (`GENOBITS_WRITE_FIXTURES=1`), and the Python side's
/// files for this one (`testdata/py_*`), each beside the raw bytes it must decode to.
#[test]
fn cross_language_fixtures() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../testdata");
    if std::env::var("GENOBITS_WRITE_FIXTURES").is_ok() {
        let c = synth::cohort(9, 2500, 21);
        let (d, p) = synth::dosages(&c, 22);
        for (name, layout, ts, tp, codec) in
            [("rust_sample_major", Layout::SampleMajor, 1024, 1, Codec::Zstd), ("rust_site_major", Layout::SiteMajor, 512, 4, Codec::Zlib)]
        {
            let mut w = Writer::new(c.sites.clone(), c.samples.clone(), opts(layout, ts, tp, codec)).unwrap();
            let calls = w.add_layer("calls", CALLS);
            let imp = w.add_layer("imputed:synthetic", IMPUTED);
            w.write_layer(calls, &c.cells, None, None);
            w.write_layer(imp, &c.cells, Some((&d, layout == Layout::SiteMajor)), Some(&p));
            std::fs::write(dir.join(format!("{name}.gb")), w.finish()).unwrap();
        }
        std::fs::write(dir.join("rust_cells.u8"), &c.cells).unwrap();
        std::fs::write(dir.join("rust_dosage.f32"), d.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    }
    let mut seen = 0;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if !(name.starts_with("py_") && name.ends_with(".gb")) {
            continue;
        }
        let cells = std::fs::read(dir.join("py_cells.u8")).unwrap();
        let r = Reader::new(std::fs::read(&path).unwrap()).unwrap();
        let m = r.n_sites;
        for p in 0..r.n_samples {
            assert_eq!(r.sample_bytes(0, p).unwrap(), &cells[p * m..(p + 1) * m], "{name} sample {p}");
            let want = Bits::from_bytes(&cells[p * m..(p + 1) * m], r.sites().unwrap());
            assert_eq!(r.all_bits(0).unwrap()[p], want);
        }
        seen += 1;
    }
    assert!(seen > 0 || std::env::var("GENOBITS_WRITE_FIXTURES").is_ok(), "no Python fixtures in testdata/: run python/tests first");
}

/// A streaming writer (site-major tiles added as rows arrive, sites given at the end) reads
/// back exactly like a file written in one go, and refuses tiles past the sites it is given.
#[test]
fn streaming_writer_matches_one_go() {
    use genobits::Tile;
    let c = synth::cohort(37, 5000, 11);
    let (n, m, ts) = (c.samples.len(), c.sites.len(), 1024);
    let o = opts(Layout::SiteMajor, ts, n, Codec::Zstd);
    let mut w = Writer::streaming(c.samples.clone(), o.clone()).unwrap();
    let l = w.add_layer("calls", CALLS);
    for st in 0..m.div_ceil(ts) {
        let (s0, s1) = (st * ts, ((st + 1) * ts).min(m));
        let mut cells = Vec::with_capacity((s1 - s0) * n);
        for s in s0..s1 {
            cells.extend((0..n).map(|p| c.cells[p * m + s]));
        }
        let ab: Vec<u8> = c.sites.alleles[s0..s1].iter().map(|a| a & 63).collect();
        w.put_tile(l, st, 0, &Tile::encode(&cells, s1 - s0, n, &ab, true));
    }
    let streamed = w.finish_with_sites(c.sites.clone()).unwrap();
    let one_go = write(&c, o.clone());
    let (a, b) = (Reader::new(&streamed[..]).unwrap(), Reader::new(&one_go[..]).unwrap());
    assert_eq!(a.sites().unwrap(), b.sites().unwrap());
    for p in [0, 5, 36] {
        assert_eq!(a.sample_bytes(0, p).unwrap(), row(&c, p));
    }
    let short = {
        let mut w = Writer::streaming(c.samples.clone(), o).unwrap();
        let l = w.add_layer("calls", CALLS);
        w.put_tile(l, 9, 0, &Tile::encode(&[], 0, n, &[], true));
        w.finish_with_sites(c.sites.clone())
    };
    assert!(short.is_err());
}
