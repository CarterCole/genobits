//! Loading an extracted matrix (see vcf.rs) as a site table plus sample-major bytes.

use genobits::sites::{chrom_code, SiteTable};
use rayon::prelude::*;
use std::path::Path;

pub struct Cohort {
    pub names: Vec<String>,
    pub sites: SiteTable,
    /// bytes[sample * n_sites + site]
    pub bytes: Vec<u8>,
}

impl Cohort {
    pub fn n(&self) -> usize {
        self.names.len()
    }
    pub fn m(&self) -> usize {
        self.sites.len()
    }
    pub fn row(&self, p: usize) -> &[u8] {
        &self.bytes[p * self.m()..(p + 1) * self.m()]
    }
}

pub fn load(dir: &Path, max_sites: Option<usize>) -> Cohort {
    let names: Vec<String> = std::fs::read_to_string(dir.join("samples.txt")).unwrap().lines().map(String::from).collect();
    let mut sites = SiteTable::default();
    for l in std::fs::read_to_string(dir.join("sites.tsv")).unwrap().lines() {
        if max_sites.is_some_and(|m| sites.len() >= m) {
            break;
        }
        let f: Vec<&str> = l.split('\t').collect();
        sites.push(chrom_code(f[0]), f[1].parse().unwrap(), f[4].parse().unwrap(), f[5].parse().unwrap(), true);
    }
    let n = names.len();
    let m = sites.len();
    let site_major = std::fs::read(dir.join("matrix.u8")).unwrap();
    assert!(site_major.len() >= n * m);
    // blocked transpose to sample-major
    let mut bytes = vec![0u8; n * m];
    const B: usize = 256;
    bytes.par_chunks_mut(B * m).enumerate().for_each(|(pb, out)| {
        let p0 = pb * B;
        let p1 = (p0 + B).min(n);
        for s0 in (0..m).step_by(B) {
            for s in s0..(s0 + B).min(m) {
                let src = &site_major[s * n..s * n + n];
                for p in p0..p1 {
                    out[(p - p0) * m + s] = src[p];
                }
            }
        }
    });
    Cohort { names, sites, bytes }
}

/// The same call without phase (alleles sorted), as an unphased chip reports it.
pub fn unphase(b: u8) -> u8 {
    if b & 0x40 == 0 {
        return b;
    }
    let (a1, a2) = ((b >> 3) & 7, b & 7);
    let (x, y) = if a1 <= a2 { (a1, a2) } else { (a2, a1) };
    (b & 0x80) | (x << 3) | y
}
