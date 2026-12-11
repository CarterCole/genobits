//! The site table: where each site is and which two alleles its 2-bit code counts.
//!
//! Every site has two allele codes, A and B (opensourcegenome codes, 0 = none). A call's 2-bit
//! value is the number of B alleles it carries. When `a_is_ref` is set, A is the genomic
//! reference and the count is the alternate-allele dosage; otherwise A and B are only labels
//! (the two alleles seen most at a site with no known reference) and the count still serves
//! IBS, kinship and Mendel checks, which need no reference.

use crate::{Error, Result};
use sha2::{Digest, Sha256};

pub const CHROM_X: u8 = 23;
pub const CHROM_Y: u8 = 24;
pub const CHROM_XY: u8 = 25;
pub const CHROM_MT: u8 = 26;

/// Chromosome code: 1-22, 23 X, 24 Y, 25 XY (pseudo-autosomal), 26 MT, 0 unknown.
pub fn chrom_code(name: &str) -> u8 {
    let n = name.strip_prefix("chr").unwrap_or(name);
    match n {
        "X" | "x" => CHROM_X,
        "Y" | "y" => CHROM_Y,
        "XY" | "PAR" => CHROM_XY,
        "MT" | "M" | "mt" => CHROM_MT,
        _ => n.parse::<u8>().ok().filter(|c| (1..=22).contains(c)).unwrap_or(0),
    }
}

pub fn chrom_name(code: u8) -> String {
    match code {
        1..=22 => code.to_string(),
        CHROM_X => "X".into(),
        CHROM_Y => "Y".into(),
        CHROM_XY => "XY".into(),
        CHROM_MT => "MT".into(),
        _ => "?".into(),
    }
}

/// Packed allele byte: bits 0-2 allele A, bits 3-5 allele B, bit 6 A is the reference.
#[inline]
pub fn pack_alleles(a: u8, b: u8, a_is_ref: bool) -> u8 {
    (a & 7) | ((b & 7) << 3) | if a_is_ref { 0x40 } else { 0 }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SiteTable {
    pub chrom: Vec<u8>,
    pub pos: Vec<u32>,
    /// Packed allele bytes, see [`pack_alleles`].
    pub alleles: Vec<u8>,
    /// rsID number (0 = none), if the table carries rsIDs.
    pub rsid: Option<Vec<u32>>,
    /// The caller's own id for each site (opensourcegenome's `site.id`), if any.
    pub key: Option<Vec<u32>>,
}

const COL_RSID: u8 = 1;
const COL_KEY: u8 = 2;

impl SiteTable {
    pub fn len(&self) -> usize {
        self.chrom.len()
    }
    pub fn is_empty(&self) -> bool {
        self.chrom.is_empty()
    }
    #[inline]
    pub fn a(&self, i: usize) -> u8 {
        self.alleles[i] & 7
    }
    #[inline]
    pub fn b(&self, i: usize) -> u8 {
        (self.alleles[i] >> 3) & 7
    }
    #[inline]
    pub fn a_is_ref(&self, i: usize) -> bool {
        self.alleles[i] & 0x40 != 0
    }

    pub fn push(&mut self, chrom: u8, pos: u32, a: u8, b: u8, a_is_ref: bool) {
        self.chrom.push(chrom);
        self.pos.push(pos);
        self.alleles.push(pack_alleles(a, b, a_is_ref));
    }

    /// Indices of the sites on `chrom` with `start <= pos < end`, in table order.
    pub fn region(&self, chrom: u8, start: u32, end: u32) -> Vec<u32> {
        (0..self.len())
            .filter(|&i| self.chrom[i] == chrom && self.pos[i] >= start && self.pos[i] < end)
            .map(|i| i as u32)
            .collect()
    }

    /// Uncompressed serialised form (the spec's "site table payload").
    pub fn to_bytes(&self) -> Vec<u8> {
        let n = self.len();
        let mut cols = 0u8;
        if self.rsid.is_some() {
            cols |= COL_RSID;
        }
        if self.key.is_some() {
            cols |= COL_KEY;
        }
        let mut out = Vec::with_capacity(8 + n * 14);
        out.extend_from_slice(&(n as u32).to_le_bytes());
        out.push(cols);
        out.extend_from_slice(&[0, 0, 0]);
        out.extend_from_slice(&self.chrom);
        out.extend_from_slice(&self.alleles);
        for p in &self.pos {
            out.extend_from_slice(&p.to_le_bytes());
        }
        for col in [&self.rsid, &self.key].into_iter().flatten() {
            for v in col {
                out.extend_from_slice(&v.to_le_bytes());
            }
        }
        out
    }

    pub fn from_bytes(b: &[u8]) -> Result<Self> {
        let bad = || Error::Format("site table truncated".into());
        if b.len() < 8 {
            return Err(bad());
        }
        let n = u32::from_le_bytes(b[0..4].try_into().unwrap()) as usize;
        let cols = b[4];
        let want = 8 + n * 6 + n * 4 * (cols.count_ones() as usize);
        if b.len() != want {
            return Err(bad());
        }
        let mut at = 8;
        let chrom = b[at..at + n].to_vec();
        at += n;
        let alleles = b[at..at + n].to_vec();
        at += n;
        let mut u32s = || {
            let v: Vec<u32> = b[at..at + 4 * n]
                .chunks_exact(4)
                .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
                .collect();
            at += 4 * n;
            v
        };
        let pos = u32s();
        let rsid = (cols & COL_RSID != 0).then(&mut u32s);
        let key = (cols & COL_KEY != 0).then(&mut u32s);
        Ok(SiteTable { chrom, pos, alleles, rsid, key })
    }

    /// First 16 bytes of the SHA-256 of [`Self::to_bytes`]: how a sample file names the
    /// shared site table it was written against.
    pub fn hash(&self) -> [u8; 16] {
        let d = Sha256::digest(self.to_bytes());
        d[..16].try_into().unwrap()
    }
}
