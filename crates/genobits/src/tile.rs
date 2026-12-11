//! A tile: a rectangle of calls (some samples × some sites) as bit-planes plus exceptions.
//!
//! Rows and columns are samples × sites in a sample-major file and sites × samples in a
//! site-major one; a plane holds one bit per cell, row after row, each row padded to whole
//! 64-bit words with zero bits. Every cell is described by the bits it sets in the six
//! planes below, read against its site's alleles A and B; a call those bits cannot describe
//! exactly is stored in the exception list as its opensourcegenome byte, and its plane bits
//! say "missing" so word operations skip it.
//!
//! H1 and H2 are the genotype: for a phased call, whether haplotype 1 / haplotype 2 carries
//! B; for an unphased call, whether it carries at least one B / two B (so H1 = 1, H2 = 0 is
//! the heterozygote); a hemizygous B sets both. Either way the count of B alleles is
//! H1 + H2, "carries B" is H1 | H2 and "two B" is H1 & H2. On disk the pair is stored
//! interleaved as 2-bit codes (bit 2k = H1, bit 2k + 1 = H2 of cell k), which compresses
//! better than two separate planes (README.md has the measurements).

use crate::osg;
use crate::{Error, Result};
use std::sync::OnceLock;

/// Phased: haplotype 1 carries B. Unphased: carries at least one B.
pub const H1: usize = 0;
/// Phased: haplotype 2 carries B. Unphased: carries two B.
pub const H2: usize = 1;
/// No call (also set for exception cells).
pub const MISS: usize = 2;
/// The call is phased.
pub const PHASED: usize = 3;
/// Hemizygous: one allele (male X/Y, MT).
pub const HEMI: usize = 4;
/// opensourcegenome's imputed bit (bit 7) is set.
pub const IMPUTED: usize = 5;
pub const N_PLANES: usize = 6;

/// Tile flag: H1 and H2 stored as interleaved 2-bit codes (always set by this writer).
pub const FLAG_PAIR: u16 = 1;

/// Plane-mask bits after the seven bit-planes.
pub const DOSE8: u16 = 1 << 8;
pub const DOSE4: u16 = 1 << 9;
pub const PROB8: u16 = 1 << 10;

#[inline]
pub fn words(bits: usize) -> usize {
    bits.div_ceil(64)
}

/// Plane bits (bit p = plane p) for a byte at a site with alleles A, B; bit 7 = exception.
fn classify(b: u8, a: u8, bb: u8) -> u8 {
    const EXC: u8 = 0x80;
    if b == 0 {
        return 1 << MISS;
    }
    let (a1, a2) = osg::alleles(b);
    let phased = b & osg::PHASED != 0;
    let mut bits = if b & osg::IMPUTED != 0 { 1 << IMPUTED } else { 0 };
    let which = |x: u8| -> Option<u8> {
        if x == a {
            Some(0)
        } else if x == bb {
            Some(1)
        } else {
            None
        }
    };
    if a1 == 0 {
        return EXC;
    }
    if a2 == 0 {
        match which(a1) {
            Some(x) if !phased => bits |= (1 << HEMI) | if x == 1 { (1 << H1) | (1 << H2) } else { 0 },
            _ => return EXC,
        }
    } else {
        let (Some(x1), Some(x2)) = (which(a1), which(a2)) else { return EXC };
        if phased {
            bits |= (1 << PHASED) | (x1 << H1) | (x2 << H2);
        } else {
            match x1 + x2 {
                1 => bits |= 1 << H1,
                2 => bits |= (1 << H1) | (1 << H2),
                _ => {}
            }
        }
    }
    if decode_cell(bits, a, bb) == b {
        bits
    } else {
        EXC
    }
}

/// The opensourcegenome byte a cell's plane bits describe at a site with alleles A, B.
fn decode_cell(bits: u8, a: u8, b: u8) -> u8 {
    if bits & (1 << MISS) != 0 {
        return 0;
    }
    let imp = if bits & (1 << IMPUTED) != 0 { osg::IMPUTED } else { 0 };
    let h1 = bits & (1 << H1) != 0;
    let h2 = bits & (1 << H2) != 0;
    if bits & (1 << HEMI) != 0 {
        return ((if h1 { b } else { a }) << 3) | imp;
    }
    let pick = |x: bool| if x { b } else { a };
    if bits & (1 << PHASED) != 0 {
        return (pick(h1) << 3) | pick(h2) | osg::PHASED | imp;
    }
    let (x, y) = match (h1, h2) {
        (false, false) => (a, a),
        (true, true) => (b, b),
        _ => (a.min(b), a.max(b)),
    };
    (x << 3) | y | imp
}

/// classify() for every (site alleles, byte): index `(ab << 8) | byte`, ab = A | B << 3.
fn encode_lut() -> &'static [u8] {
    static LUT: OnceLock<Vec<u8>> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut t = vec![0u8; 64 * 256];
        for ab in 0..64usize {
            for byte in 0..256usize {
                t[(ab << 8) | byte] = classify(byte as u8, (ab & 7) as u8, (ab >> 3) as u8);
            }
        }
        t
    })
}

/// decode_cell() for every (site alleles, plane bits): index `(ab << 6) | bits`.
fn decode_lut() -> &'static [u8] {
    static LUT: OnceLock<Vec<u8>> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut t = vec![0u8; 64 * 64];
        for ab in 0..64usize {
            for bits in 0..64usize {
                t[(ab << 6) | bits] = decode_cell(bits as u8, (ab & 7) as u8, (ab >> 3) as u8);
            }
        }
        t
    })
}

/// For each byte b: a u64 whose byte i is bit i of b.
fn spread8() -> &'static [u64; 256] {
    static T: OnceLock<[u64; 256]> = OnceLock::new();
    T.get_or_init(|| std::array::from_fn(|b| (0..8).fold(0u64, |acc, i| acc | ((((b >> i) & 1) as u64) << (8 * i)))))
}

/// Quantised dosage cells of an imputed layer (see [`crate::dose`]).
#[derive(Clone, Debug, PartialEq)]
pub enum Dose {
    /// One byte per cell: dosage = code / 127, 255 = none.
    Q8(Vec<u8>),
    /// One nibble per cell, low nibble first: dosage = code / 7, 15 = none.
    Q4(Vec<u8>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Tile {
    pub rows: usize,
    pub cols: usize,
    /// Bit-planes by id; `None` = all zero.
    pub planes: [Option<Vec<u64>>; N_PLANES],
    /// (cell index = row * cols + col, opensourcegenome byte), sorted by cell.
    pub exceptions: Vec<(u32, u8)>,
    pub dose: Option<Dose>,
    /// Posterior probability of the call, code / 255.
    pub prob: Option<Vec<u8>>,
    /// Store H1/H2 interleaved (FLAG_PAIR). Off only to measure the alternative.
    pub pair: bool,
}

/// Spread the 32 bits of `x` to the even bit positions of a u64.
#[inline]
pub fn spread(x: u32) -> u64 {
    let mut x = x as u64;
    x = (x | (x << 16)) & 0x0000_FFFF_0000_FFFF;
    x = (x | (x << 8)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x << 4)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x << 2)) & 0x3333_3333_3333_3333;
    (x | (x << 1)) & 0x5555_5555_5555_5555
}

/// Gather the even bits of `x` into a u32 (inverse of [`spread`]).
#[inline]
pub fn compact(x: u64) -> u32 {
    let mut x = x & 0x5555_5555_5555_5555;
    x = (x | (x >> 1)) & 0x3333_3333_3333_3333;
    x = (x | (x >> 2)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x >> 4)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x >> 8)) & 0x0000_FFFF_0000_FFFF;
    (x | (x >> 16)) as u32
}

/// Interleave two planes word by word: word k of each becomes words 2k, 2k + 1 of 2-bit codes.
pub fn interleave(h1: &[u64], h2: &[u64]) -> Vec<u64> {
    let mut out = Vec::with_capacity(2 * h1.len());
    for (&x, &y) in h1.iter().zip(h2) {
        out.push(spread(x as u32) | (spread(y as u32) << 1));
        out.push(spread((x >> 32) as u32) | (spread((y >> 32) as u32) << 1));
    }
    out
}

pub fn deinterleave(codes: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let n = codes.len() / 2;
    let (mut h1, mut h2) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for k in 0..n {
        let (lo, hi) = (codes[2 * k], codes[2 * k + 1]);
        h1.push(compact(lo) as u64 | ((compact(hi) as u64) << 32));
        h2.push(compact(lo >> 1) as u64 | ((compact(hi >> 1) as u64) << 32));
    }
    (h1, h2)
}

impl Tile {
    pub fn wpr(&self) -> usize {
        words(self.cols)
    }

    /// Encode a rows × cols matrix of opensourcegenome bytes (row-major). `ab[s]` is the
    /// packed alleles of the tile's s-th site (A | B << 3, as in the site table's low 6 bits);
    /// sites are the columns, or the rows when `site_major`.
    pub fn encode(bytes: &[u8], rows: usize, cols: usize, ab: &[u8], site_major: bool) -> Tile {
        assert_eq!(bytes.len(), rows * cols);
        assert_eq!(ab.len(), if site_major { rows } else { cols });
        let lut = encode_lut();
        let wpr = words(cols);
        let mut planes: [Vec<u64>; N_PLANES] = std::array::from_fn(|_| vec![0u64; rows * wpr]);
        let mut exceptions = Vec::new();
        let mut seen = 0u8;
        for r in 0..rows {
            let row = &bytes[r * cols..(r + 1) * cols];
            for w in 0..wpr {
                let c0 = w * 64;
                let c1 = (c0 + 64).min(cols);
                let mut acc = [0u64; N_PLANES];
                let mut any = 0u8;
                for c in c0..c1 {
                    let site_ab = if site_major { ab[r] } else { ab[c] } & 63;
                    let mut v = lut[((site_ab as usize) << 8) | row[c] as usize];
                    if v & 0x80 != 0 {
                        exceptions.push(((r * cols + c) as u32, row[c]));
                        v = 1 << MISS;
                    }
                    any |= v;
                    let k = c - c0;
                    // the common planes unrolled; the rest only when this word has them
                    acc[H1] |= ((v & 1) as u64) << k;
                    acc[H2] |= (((v >> 1) & 1) as u64) << k;
                    if v & 0x3C != 0 {
                        for (p, a) in acc.iter_mut().enumerate().skip(2) {
                            *a |= (((v >> p) & 1) as u64) << k;
                        }
                    }
                }
                seen |= any;
                for p in 0..N_PLANES {
                    planes[p][r * wpr + w] = acc[p];
                }
            }
        }
        let planes = std::array::from_fn(|p| {
            let v = std::mem::take(&mut planes[p]);
            (seen & (1 << p) != 0).then_some(v)
        });
        Tile { rows, cols, planes, exceptions, dose: None, prob: None, pair: true }
    }

    /// The plane bits of one cell.
    #[inline]
    pub fn cell_bits(&self, r: usize, c: usize) -> u8 {
        let i = r * self.wpr() + c / 64;
        let k = c % 64;
        let mut v = 0u8;
        for (p, plane) in self.planes.iter().enumerate() {
            if let Some(pl) = plane {
                v |= (((pl[i] >> k) & 1) as u8) << p;
            }
        }
        v
    }

    /// Decode back to the row-major matrix of opensourcegenome bytes.
    pub fn decode(&self, ab: &[u8], site_major: bool) -> Vec<u8> {
        let lut = decode_lut();
        let (rows, cols, wpr) = (self.rows, self.cols, self.wpr());
        let mut out = vec![0u8; rows * cols];
        let present: Vec<(usize, &Vec<u64>)> =
            self.planes.iter().enumerate().filter_map(|(p, pl)| pl.as_ref().map(|v| (p, v))).collect();
        for r in 0..rows {
            for w in 0..wpr {
                let c0 = w * 64;
                let c1 = (c0 + 64).min(cols);
                let mut ws = [0u64; N_PLANES];
                for &(p, v) in &present {
                    ws[p] = v[r * wpr + w];
                }
                let row = &mut out[r * cols + c0..r * cols + c1];
                // 8 cells at a time: each plane's byte spread to one bit per cell byte
                for (j, chunk) in row.chunks_mut(8).enumerate() {
                    let mut v = 0u64;
                    for &(p, _) in &present {
                        v |= spread8()[((ws[p] >> (8 * j)) & 0xff) as usize] << p;
                    }
                    for (i, cell) in chunk.iter_mut().enumerate() {
                        let bits = ((v >> (8 * i)) & 0x3f) as usize;
                        let site_ab = if site_major { ab[r] } else { ab[c0 + 8 * j + i] } & 63;
                        *cell = lut[((site_ab as usize) << 6) | bits];
                    }
                }
            }
        }
        for &(i, b) in &self.exceptions {
            out[i as usize] = b;
        }
        out
    }

    fn paired(&self) -> bool {
        self.pair && (self.planes[H1].is_some() || self.planes[H2].is_some())
    }

    pub fn plane_mask(&self) -> u16 {
        let mut m = 0u16;
        for (p, pl) in self.planes.iter().enumerate() {
            if pl.is_some() {
                m |= 1 << p;
            }
        }
        if self.paired() {
            m |= (1 << H1) | (1 << H2);
        }
        match self.dose {
            Some(Dose::Q8(_)) => m |= DOSE8,
            Some(Dose::Q4(_)) => m |= DOSE4,
            None => {}
        }
        if self.prob.is_some() {
            m |= PROB8;
        }
        m
    }

    /// The tile payload (uncompressed), as laid out in SPEC.md.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        let paired = self.paired();
        out.extend_from_slice(&self.plane_mask().to_le_bytes());
        out.extend_from_slice(&(if paired { FLAG_PAIR } else { 0 }).to_le_bytes());
        out.extend_from_slice(&(self.rows as u32).to_le_bytes());
        out.extend_from_slice(&(self.cols as u32).to_le_bytes());
        let mut skip = 0;
        if paired {
            let zero = vec![0u64; self.rows * self.wpr()];
            let h1 = self.planes[H1].as_deref().unwrap_or(&zero);
            let h2 = self.planes[H2].as_deref().unwrap_or(&zero);
            for w in interleave(h1, h2) {
                out.extend_from_slice(&w.to_le_bytes());
            }
            skip = 2;
        }
        for pl in self.planes.iter().skip(skip).flatten() {
            for w in pl {
                out.extend_from_slice(&w.to_le_bytes());
            }
        }
        out.extend_from_slice(&(self.exceptions.len() as u32).to_le_bytes());
        let mut prev: i64 = -1;
        for &(i, _) in &self.exceptions {
            let mut d = (i as i64 - prev - 1) as u64;
            prev = i as i64;
            loop {
                let byte = (d & 0x7f) as u8;
                d >>= 7;
                if d == 0 {
                    out.push(byte);
                    break;
                }
                out.push(byte | 0x80);
            }
        }
        out.extend(self.exceptions.iter().map(|&(_, b)| b));
        match &self.dose {
            Some(Dose::Q8(v)) | Some(Dose::Q4(v)) => out.extend_from_slice(v),
            None => {}
        }
        if let Some(p) = &self.prob {
            out.extend_from_slice(p);
        }
        out
    }

    pub fn from_bytes(b: &[u8]) -> Result<Tile> {
        let bad = |m: &str| Error::Format(format!("tile: {m}"));
        let mut at = 0usize;
        let mut take = |n: usize| -> Result<&[u8]> {
            let s = b.get(at..at + n).ok_or_else(|| bad("truncated"))?;
            at += n;
            Ok(s)
        };
        let mask = u16::from_le_bytes(take(2)?.try_into().unwrap());
        let flags = u16::from_le_bytes(take(2)?.try_into().unwrap());
        if flags & !FLAG_PAIR != 0 {
            return Err(Error::Unsupported(format!("tile flags {flags:#x}")));
        }
        let pair = flags & FLAG_PAIR != 0;
        if pair && mask & 3 != 3 {
            return Err(bad("paired planes need both H1 and H2 bits"));
        }
        let rows = u32::from_le_bytes(take(4)?.try_into().unwrap()) as usize;
        let cols = u32::from_le_bytes(take(4)?.try_into().unwrap()) as usize;
        if mask & !(0x3F | DOSE8 | DOSE4 | PROB8) != 0 || (mask & DOSE8 != 0 && mask & DOSE4 != 0) {
            return Err(Error::Unsupported(format!("tile plane mask {mask:#x}")));
        }
        let n = rows * words(cols);
        let mut planes: [Option<Vec<u64>>; N_PLANES] = Default::default();
        let words_of = |raw: &[u8]| -> Vec<u64> { raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect() };
        if pair {
            let (h1, h2) = deinterleave(&words_of(take(2 * n * 8)?));
            planes[H1] = Some(h1);
            planes[H2] = Some(h2);
        }
        for (p, slot) in planes.iter_mut().enumerate().skip(if pair { 2 } else { 0 }) {
            if mask & (1 << p) != 0 {
                let raw = take(n * 8)?;
                *slot = Some(raw.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect());
            }
        }
        let n_exc = u32::from_le_bytes(take(4)?.try_into().unwrap()) as usize;
        let mut idx = Vec::with_capacity(n_exc);
        let mut prev: i64 = -1;
        for _ in 0..n_exc {
            let mut d = 0u64;
            let mut shift = 0;
            loop {
                let byte = take(1)?[0];
                d |= ((byte & 0x7f) as u64) << shift;
                shift += 7;
                if byte & 0x80 == 0 {
                    break;
                }
                if shift > 63 {
                    return Err(bad("varint"));
                }
            }
            prev += d as i64 + 1;
            if prev as usize >= rows * cols {
                return Err(bad("exception outside tile"));
            }
            idx.push(prev as u32);
        }
        let vals = take(n_exc)?;
        let exceptions = idx.into_iter().zip(vals.iter().copied()).collect();
        let cells = rows * cols;
        let dose = if mask & DOSE8 != 0 {
            Some(Dose::Q8(take(cells)?.to_vec()))
        } else if mask & DOSE4 != 0 {
            Some(Dose::Q4(take(cells.div_ceil(2))?.to_vec()))
        } else {
            None
        };
        let prob = if mask & PROB8 != 0 { Some(take(cells)?.to_vec()) } else { None };
        if at != b.len() {
            return Err(bad("trailing bytes"));
        }
        Ok(Tile { rows, cols, planes, exceptions, dose, prob, pair })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_byte_at_every_site_round_trips() {
        // all 256 bytes against all 64 (A, B) pairs, as one tile each way round
        let ab: Vec<u8> = (0..64).collect();
        let mut m = Vec::new();
        for byte in 0..=255u8 {
            m.extend(std::iter::repeat_n(byte, 64));
        }
        let t = Tile::encode(&m, 256, 64, &ab, false);
        assert_eq!(t.decode(&ab, false), m);
        let back = Tile::from_bytes(&t.to_bytes()).unwrap();
        assert_eq!(back, t);
        // site-major: transpose
        let mut mt = vec![0u8; 64 * 256];
        for r in 0..256 {
            for c in 0..64 {
                mt[c * 256 + r] = m[r * 64 + c];
            }
        }
        let t2 = Tile::encode(&mt, 64, 256, &ab, true);
        assert_eq!(t2.decode(&ab, true), mt);
    }

    #[test]
    fn ordinary_calls_need_no_exceptions() {
        let (a, b) = (osg::A, osg::G);
        let ab = [a | (b << 3)];
        let calls = [
            osg::encode(&[a, a], false, false),
            osg::encode(&[a, b], false, false),
            osg::encode(&[b, b], false, false),
            osg::encode(&[a, b], true, false),
            osg::encode(&[b, a], true, false),
            osg::encode(&[b], false, false),
            osg::encode(&[a], false, true),
            0,
        ];
        for c in calls {
            let t = Tile::encode(&[c], 1, 1, &ab, false);
            assert!(t.exceptions.is_empty(), "{c:#x}");
            assert_eq!(t.decode(&ab, false), vec![c]);
        }
        let third = osg::encode(&[a, osg::C], false, false);
        let t = Tile::encode(&[third], 1, 1, &ab, false);
        assert_eq!(t.exceptions, vec![(0, third)]);
        assert_eq!(t.cell_bits(0, 0), 1 << MISS);
    }
}
