//! Synthetic cohorts with every case the format must carry: SNVs and indels against a known
//! reference, sites with no known reference, multi-allelic sites (third-allele calls), a
//! site whose two alleles share a code, monomorphic sites, male X/Y and MT hemizygous calls,
//! a pseudo-autosomal stretch, missing calls (scattered and in runs), phased people, imputed
//! bytes and a sprinkling of arbitrary bytes. Deterministic for a seed. For tests, fixtures and
//! benchmarks: never real people.

use crate::file::SampleInfo;
use crate::osg;
use crate::sites::{SiteTable, CHROM_MT, CHROM_X, CHROM_XY, CHROM_Y};

pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    /// Uniform in [0, 1).
    pub fn f(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

pub struct Cohort {
    pub sites: SiteTable,
    pub samples: Vec<SampleInfo>,
    /// Sample-major opensourcegenome bytes: `cells[p * n_sites + s]`.
    pub cells: Vec<u8>,
    /// Third allele code per site (0 = none): calls using it are exceptions.
    pub third: Vec<u8>,
}

const BASES: [u8; 4] = [osg::A, osg::C, osg::G, osg::T];

pub fn cohort(n_samples: usize, n_sites: usize, seed: u64) -> Cohort {
    let mut rng = Rng::new(seed);
    let mut sites = SiteTable { rsid: Some(Vec::new()), ..Default::default() };
    let mut third = Vec::with_capacity(n_sites);
    let mut freq = Vec::with_capacity(n_sites);
    // chromosome stretches in genomic order
    let plan: [(u8, f64); 6] = [(1, 0.0), (CHROM_X, 0.94), (CHROM_XY, 0.975), (CHROM_Y, 0.98), (CHROM_MT, 0.995), (0, 1.0)];
    for s in 0..n_sites {
        let frac = s as f64 / n_sites as f64;
        let mut chrom = plan.iter().rev().find(|(_, start)| frac >= *start).map(|p| p.0).unwrap_or(1);
        if chrom == 1 {
            chrom = 1 + ((frac / 0.94) * 22.0).floor().min(21.0) as u8;
        }
        if chrom == 0 {
            chrom = CHROM_MT;
        }
        let pos = 10_000 + (s as u32) * 997;
        let kind = rng.f();
        let a = BASES[rng.below(4) as usize];
        let mut b = BASES[rng.below(4) as usize];
        if b == a {
            b = BASES[(BASES.iter().position(|&x| x == a).unwrap() + 1) % 4];
        }
        let (a, b, a_is_ref, t) = if kind < 0.03 {
            (osg::D, osg::I, true, 0) // indel
        } else if kind < 0.05 {
            (a, b, false, 0) // no known reference: A, B are the alleles seen
        } else if kind < 0.07 {
            let c = BASES.iter().copied().find(|&x| x != a && x != b).unwrap();
            (a, b, true, c) // multi-allelic
        } else if kind < 0.08 {
            (a, 0, true, 0) // monomorphic in the sources: no B
        } else if kind < 0.081 {
            (osg::OTHER, osg::OTHER, false, 0) // both alleles "other"
        } else {
            (a, b, true, 0)
        };
        sites.push(chrom, pos, a, b, a_is_ref);
        sites.rsid.as_mut().unwrap().push(if rng.f() < 0.9 { 1000 + s as u32 } else { 0 });
        third.push(t);
        freq.push(if b == 0 { 0.0 } else { 0.5 * rng.f().powi(2) });
    }
    let samples: Vec<SampleInfo> =
        (0..n_samples).map(|p| SampleInfo { name: format!("SYN{p:05}"), sex: 1 + (rng.below(2) as u8) }).collect();
    let mut cells = vec![0u8; n_samples * n_sites];
    for (p, info) in samples.iter().enumerate() {
        let male = info.sex == 1;
        let phased = p % 4 == 0;
        let imputed_rate = if p % 7 == 3 { 0.05 } else { 0.0 };
        let row = &mut cells[p * n_sites..(p + 1) * n_sites];
        for s in 0..n_sites {
            let (a, b) = (sites.a(s), sites.b(s));
            let f = freq[s];
            let draw = |rng: &mut Rng| if b != 0 && rng.f() < f { b } else { a };
            let chrom = sites.chrom[s];
            let hemi = chrom == CHROM_MT || (male && (chrom == CHROM_X || chrom == CHROM_Y));
            if chrom == CHROM_Y && !male {
                continue; // no call
            }
            let imp = rng.f() < imputed_rate;
            let x = draw(&mut rng);
            let mut y = draw(&mut rng);
            if third[s] != 0 && rng.f() < 0.1 {
                y = third[s];
            }
            row[s] = if hemi { osg::encode(&[x], false, imp) } else { osg::encode(&[x, y], phased, imp) };
        }
        // missing: scattered and in runs
        for s in 0..n_sites {
            if rng.f() < 0.01 {
                row[s] = 0;
            }
        }
        for _ in 0..(n_sites / 20_000).max(1) {
            let s0 = rng.below(n_sites as u64) as usize;
            let s1 = (s0 + 50 + rng.below(500) as usize).min(n_sites);
            row[s0..s1].fill(0);
        }
        // arbitrary bytes, including ones opensourcegenome never writes
        for _ in 0..(n_sites / 5000).max(1) {
            let s = rng.below(n_sites as u64) as usize;
            row[s] = rng.below(256) as u8;
        }
    }
    Cohort { sites, samples, cells, third }
}

/// Synthetic dosages for an imputed layer: NaN where `cells` has no call, else the call's B
/// count blurred toward a site frequency.
pub fn dosages(c: &Cohort, seed: u64) -> (Vec<f32>, Vec<f32>) {
    let mut rng = Rng::new(seed);
    let m = c.sites.len();
    let mut d = vec![f32::NAN; c.cells.len()];
    let mut p = vec![f32::NAN; c.cells.len()];
    for (i, &byte) in c.cells.iter().enumerate() {
        if byte == 0 || rng.f() < 0.3 {
            continue;
        }
        let s = i % m;
        let (a1, a2) = osg::alleles(byte);
        let b = c.sites.b(s);
        let g = (a1 == b && b != 0) as u8 as f32 + (a2 == b && b != 0) as u8 as f32;
        let w = 0.4 + 0.6 * rng.f() as f32;
        d[i] = w * g + (1.0 - w) * 0.6;
        p[i] = 0.5 + 0.5 * rng.f() as f32;
    }
    (d, p)
}
