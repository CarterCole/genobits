//! Comparisons as word operations on one person's planes.
//!
//! With x = alt1 (carries B: H1 | H2), y = alt2 (two B: H1 & H2), c = called:
//! hom-A = !x, het = x & !y, hom-B = y. Hemizygous calls read as homozygous (as PLINK reads male X). Exception
//! cells (third alleles and the like) are not called here, so every count below is over
//! sites where both (or all three) people have a call the planes describe.

use crate::sites::SiteTable;
use crate::tile::{self, Tile};

/// One person's calls over all sites of a file, ready for word operations.
#[derive(Clone, Debug, PartialEq)]
pub struct Bits {
    pub n: usize,
    pub alt1: Vec<u64>,
    pub alt2: Vec<u64>,
    /// 1 where there is a call the planes describe; padding bits are 0.
    pub called: Vec<u64>,
}

#[inline]
fn tail_mask(n: usize) -> u64 {
    if n % 64 == 0 {
        !0
    } else {
        (1u64 << (n % 64)) - 1
    }
}

impl Bits {
    pub fn empty(n: usize) -> Bits {
        let w = tile::words(n);
        Bits { n, alt1: vec![0; w], alt2: vec![0; w], called: vec![0; w] }
    }

    /// From a row of opensourcegenome bytes, one per site of `sites`.
    pub fn from_bytes(bytes: &[u8], sites: &SiteTable) -> Bits {
        let ab: Vec<u8> = sites.alleles.iter().map(|a| a & 63).collect();
        Bits::from_tile_row(&Tile::encode(bytes, 1, bytes.len(), &ab, false), 0, 0)
    }

    /// Copy row `r` of a sample-major tile into this person's words, starting at site `at`
    /// (a multiple of 64). `Bits::empty` + this for each tile builds a whole person.
    pub fn from_tile_row(t: &Tile, r: usize, at: usize) -> Bits {
        let mut b = Bits::empty(at + t.cols);
        b.fill_from_tile_row(t, r, at);
        b
    }

    pub fn fill_from_tile_row(&mut self, t: &Tile, r: usize, at: usize) {
        assert!(at % 64 == 0 && at + t.cols <= self.n);
        let wpr = t.wpr();
        let w0 = at / 64;
        let row = |p: usize| t.planes[p].as_ref().map(|v| &v[r * wpr..(r + 1) * wpr]);
        let (h1, h2, m) = (row(tile::H1), row(tile::H2), row(tile::MISS));
        for k in 0..wpr {
            let valid = if k == wpr - 1 { tail_mask(t.cols) } else { !0 };
            let (a, b) = (h1.map_or(0, |v| v[k]), h2.map_or(0, |v| v[k]));
            self.alt1[w0 + k] = a | b;
            self.alt2[w0 + k] = a & b;
            self.called[w0 + k] = !m.map_or(0, |v| v[k]) & valid;
        }
    }

    /// A copy with calls kept only where `mask` is set (e.g. [`autosomal_mask`]).
    pub fn restrict(&self, mask: &[u64]) -> Bits {
        let mut b = self.clone();
        for (c, m) in b.called.iter_mut().zip(mask) {
            *c &= m;
        }
        b
    }

    /// (B alleles carried, sites called). Alt-allele dosage sum where A is the reference.
    /// Hemizygous B counts 2 here, as a homozygote; subtract `hemi` counts to get alleles.
    pub fn dosage_sum(&self) -> (u64, u64) {
        let mut s = 0u64;
        let mut c = 0u64;
        for i in 0..self.called.len() {
            s += ((self.alt1[i] & self.called[i]).count_ones() + (self.alt2[i] & self.called[i]).count_ones()) as u64;
            c += self.called[i].count_ones() as u64;
        }
        (s, c)
    }
}

/// Sites on chromosomes 1-22.
pub fn autosomal_mask(sites: &SiteTable) -> Vec<u64> {
    let mut m = vec![0u64; tile::words(sites.len())];
    for (i, &c) in sites.chrom.iter().enumerate() {
        if (1..=22).contains(&c) {
            m[i / 64] |= 1 << (i % 64);
        }
    }
    m
}

/// Pairwise counts over sites both people have called.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ibs {
    pub called: u64,
    pub ibs0: u64,
    pub ibs2: u64,
    /// Both heterozygous.
    pub het_het: u64,
    pub het_i: u64,
    pub het_j: u64,
}

impl Ibs {
    pub fn ibs1(&self) -> u64 {
        self.called - self.ibs0 - self.ibs2
    }
    /// Alleles shared identical by state, as a share of 2 × called.
    pub fn allele_sharing(&self) -> f64 {
        (self.ibs1() + 2 * self.ibs2) as f64 / (2 * self.called).max(1) as f64
    }
    /// KING-robust kinship (Manichaikul et al. 2010, within-family form):
    /// (N_het,het - 2 N_ibs0) / (N_het,i + N_het,j). ~0.5 twins, 0.25 first degree.
    pub fn king(&self) -> f64 {
        (self.het_het as f64 - 2.0 * self.ibs0 as f64) / ((self.het_i + self.het_j) as f64).max(1.0)
    }
    /// KING-robust between-family form: denominator 2 × min(N_het,i, N_het,j), plus 1/2 - 1/4 ×
    /// (N_het,i + N_het,j)/min. As in KING's `--kinship` output.
    pub fn king_between(&self) -> f64 {
        let m = self.het_i.min(self.het_j).max(1) as f64;
        0.5 - 0.25 * (self.het_i + self.het_j) as f64 / m + (self.het_het as f64 - 2.0 * self.ibs0 as f64) / (2.0 * m)
    }
}

#[inline(always)]
fn ibs_words(acc: &mut Ibs, xi: &[u64], yi: &[u64], ci: &[u64], xj: &[u64], yj: &[u64], cj: &[u64]) {
    let (mut called, mut i0, mut i2, mut hh, mut hi_, mut hj_) = (0u32, 0u32, 0u32, 0u32, 0u32, 0u32);
    let n = xi.len();
    // chunks short enough that the u32 counters cannot overflow
    for k in 0..n {
        let c = ci[k] & cj[k];
        let (a, b, x, y) = (xi[k], yi[k], xj[k], yj[k]);
        let ibs0 = ((b & !x) | (y & !a)) & c;
        let ibs2 = !(a ^ x) & !(b ^ y) & c;
        let hi = a & !b & c;
        let hj = x & !y & c;
        called += c.count_ones();
        i0 += ibs0.count_ones();
        i2 += ibs2.count_ones();
        hi_ += hi.count_ones();
        hj_ += hj.count_ones();
        hh += (hi & hj).count_ones();
    }
    acc.called += called as u64;
    acc.ibs0 += i0 as u64;
    acc.ibs2 += i2 as u64;
    acc.het_het += hh as u64;
    acc.het_i += hi_ as u64;
    acc.het_j += hj_ as u64;
}

/// IBS0/IBS1/IBS2 and heterozygote counts for one pair.
pub fn ibs(i: &Bits, j: &Bits) -> Ibs {
    let mut acc = Ibs::default();
    for (s, e) in chunks(i.called.len(), 1 << 20) {
        ibs_words(&mut acc, &i.alt1[s..e], &i.alt2[s..e], &i.called[s..e], &j.alt1[s..e], &j.alt2[s..e], &j.called[s..e]);
    }
    acc
}

fn chunks(n: usize, size: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..n).step_by(size).map(move |s| (s, (s + size).min(n)))
}

/// Sites where the two people are opposite homozygotes (IBS0), in site order: the breaks
/// between candidate IBD segments, found a word at a time with trailing-zero counts.
pub fn ibs0_sites(i: &Bits, j: &Bits) -> Vec<u32> {
    let mut out = Vec::new();
    for k in 0..i.called.len() {
        let c = i.called[k] & j.called[k];
        let mut w = ((i.alt2[k] & !j.alt1[k]) | (j.alt2[k] & !i.alt1[k])) & c;
        while w != 0 {
            out.push((k * 64) as u32 + w.trailing_zeros());
            w &= w - 1;
        }
    }
    out
}

/// Index of pair (i, j), i < j, in the upper-triangle order [`ibs_all_pairs`] returns.
pub fn pair_index(i: usize, j: usize, n: usize) -> usize {
    debug_assert!(i < j && j < n);
    i * (2 * n - i - 1) / 2 + (j - i - 1)
}

/// Every pair i < j, cache-blocked: blocks of samples × runs of words small enough to stay in
/// cache while every pair in the block is counted. `par` runs blocks of i on its own threads
/// (pass e.g. a rayon `par_iter` wrapper); single-threaded when `None`.
pub fn ibs_all_pairs(samples: &[Bits], par: Option<&dyn Fn(usize, &(dyn Fn(usize) -> Vec<(usize, Ibs)> + Sync)) -> Vec<Vec<(usize, Ibs)>>>) -> Vec<Ibs> {
    const SB: usize = 32;
    const WB: usize = 512;
    let n = samples.len();
    let words = samples.first().map_or(0, |s| s.called.len());
    let n_blocks = n.div_ceil(SB);
    let block = |bi: usize| -> Vec<(usize, Ibs)> {
        let i0 = bi * SB;
        let i1 = (i0 + SB).min(n);
        let mut acc: Vec<Ibs> = vec![Ibs::default(); (i1 - i0) * n];
        for (ws, we) in chunks(words, WB) {
            for j_block in (i0..n).step_by(SB) {
                let j1 = (j_block + SB).min(n);
                for i in i0..i1 {
                    let si = &samples[i];
                    for j in j_block.max(i + 1)..j1 {
                        let sj = &samples[j];
                        ibs_words(
                            &mut acc[(i - i0) * n + j],
                            &si.alt1[ws..we], &si.alt2[ws..we], &si.called[ws..we],
                            &sj.alt1[ws..we], &sj.alt2[ws..we], &sj.called[ws..we],
                        );
                    }
                }
            }
        }
        let mut out = Vec::new();
        for i in i0..i1 {
            for j in i + 1..n {
                out.push((pair_index(i, j, n), acc[(i - i0) * n + j]));
            }
        }
        out
    };
    let parts: Vec<Vec<(usize, Ibs)>> = match par {
        Some(p) => p(n_blocks, &block),
        None => (0..n_blocks).map(block).collect(),
    };
    let mut res = vec![Ibs::default(); n * n.saturating_sub(1) / 2];
    for part in parts {
        for (k, v) in part {
            res[k] = v;
        }
    }
    res
}

/// Mendelian errors in a trio: (errors, sites all three have called). A child's call is an
/// error when no allele from one parent and one from the other could make it. Restrict to
/// autosomes first (a son's X comes from his mother alone).
pub fn mendel(child: &Bits, mother: &Bits, father: &Bits) -> (u64, u64) {
    let mut errs = 0u64;
    let mut checked = 0u64;
    for k in 0..child.called.len() {
        let c = child.called[k] & mother.called[k] & father.called[k];
        let (xc, yc) = (child.alt1[k], child.alt2[k]);
        let (xm, ym) = (mother.alt1[k], mother.alt2[k]);
        let (xf, yf) = (father.alt1[k], father.alt2[k]);
        let (am, af) = (!xm, !xf); // hom-A
        let e = (am & af & xc) | (ym & yf & !yc) | (yc & (am | af)) | (!xc & (ym | yf));
        errs += (e & c).count_ones() as u64;
        checked += c.count_ones() as u64;
    }
    (errs, checked)
}

/// Transpose a 64 x 64 bit matrix in place: bit j of word i <-> bit i of word j.
pub fn transpose64(a: &mut [u64; 64]) {
    let mut j = 32;
    let mut m: u64 = 0x0000_0000_FFFF_FFFF;
    while j != 0 {
        let mut k = 0;
        while k < 64 {
            let t = ((a[k] >> j) ^ a[k + j]) & m;
            a[k + j] ^= t;
            a[k] ^= t << j;
            k = (k + j + 1) & !j;
        }
        j >>= 1;
        m ^= m << j;
    }
}
