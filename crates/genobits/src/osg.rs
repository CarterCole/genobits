//! opensourcegenome's one-byte genotype form, which genobits stores losslessly.
//!
//! ```text
//! bit 7     imputed
//! bit 6     phased (allele 1 / allele 2 are haplotype 1 / haplotype 2)
//! bits 3-5  allele 1 code
//! bits 0-2  allele 2 code  (0 with allele 1 set = hemizygous: male X/Y, MT)
//! ```
//!
//! Allele codes: 1 A, 2 C, 3 G, 4 T, 5 D (deletion / shorter), 6 I (insertion / longer),
//! 7 other; 0 = none. Unphased diploid calls keep their alleles sorted. A byte of 0 is no call.

pub const PHASED: u8 = 0x40;
pub const IMPUTED: u8 = 0x80;
pub const GENO_MASK: u8 = 0x3F;

pub const A: u8 = 1;
pub const C: u8 = 2;
pub const G: u8 = 3;
pub const T: u8 = 4;
pub const D: u8 = 5;
pub const I: u8 = 6;
pub const OTHER: u8 = 7;

/// Allele code of a one-letter allele name (`A C G T D I`), else 7 (other).
pub fn code(letter: u8) -> u8 {
    match letter.to_ascii_uppercase() {
        b'A' => A,
        b'C' => C,
        b'G' => G,
        b'T' => T,
        b'D' => D,
        b'I' => I,
        _ => OTHER,
    }
}

/// Letter of an allele code (`?` for 7, `-` for 0).
pub fn letter(code: u8) -> char {
    b"-ACGTDI?"[(code & 7) as usize] as char
}

/// The byte for a call, as opensourcegenome's `store.encode` writes it.
/// `alleles` holds 0 (no call), 1 (hemizygous) or 2 allele codes.
pub fn encode(alleles: &[u8], phased: bool, imputed: bool) -> u8 {
    let imp = if imputed { IMPUTED } else { 0 };
    match *alleles {
        [] => 0,
        [a] => (a << 3) | imp,
        [a, b, ..] => {
            let (x, y) = if phased || a <= b { (a, b) } else { (b, a) };
            (x << 3) | y | if phased { PHASED } else { 0 } | imp
        }
    }
}

/// Allele codes of a byte: (allele 1, allele 2), 0 where absent.
#[inline]
pub fn alleles(b: u8) -> (u8, u8) {
    ((b >> 3) & 7, b & 7)
}
