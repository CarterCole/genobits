//! Quantised dosages (expected count of B alleles, 0..2) and probabilities for imputed layers.
//!
//! 8-bit: code = round(d × 127), so 0, 1 and 2 are exact (0, 127, 254); 255 = none.
//! 4-bit: code = round(d × 7), 0, 1, 2 exact (0, 7, 14); 15 = none. Two cells a byte, the
//! lower-numbered cell in the low nibble. Probability: code = round(p × 255).
//! README.md gives the r² each loses against exact dosages.

pub const NONE8: u8 = 255;
pub const NONE4: u8 = 15;

#[inline]
pub fn q8(d: f32) -> u8 {
    if d.is_nan() {
        NONE8
    } else {
        (d.clamp(0.0, 2.0) * 127.0).round() as u8
    }
}

#[inline]
pub fn dq8(c: u8) -> f32 {
    if c == NONE8 {
        f32::NAN
    } else {
        c as f32 / 127.0
    }
}

#[inline]
pub fn q4(d: f32) -> u8 {
    if d.is_nan() {
        NONE4
    } else {
        (d.clamp(0.0, 2.0) * 7.0).round() as u8
    }
}

#[inline]
pub fn dq4(c: u8) -> f32 {
    if c == NONE4 {
        f32::NAN
    } else {
        c as f32 / 7.0
    }
}

pub fn pack8(d: &[f32]) -> Vec<u8> {
    d.iter().map(|&x| q8(x)).collect()
}

pub fn unpack8(c: &[u8]) -> Vec<f32> {
    c.iter().map(|&x| dq8(x)).collect()
}

pub fn pack4(d: &[f32]) -> Vec<u8> {
    d.chunks(2).map(|p| q4(p[0]) | (p.get(1).map_or(NONE4, |&x| q4(x)) << 4)).collect()
}

pub fn unpack4(c: &[u8], n: usize) -> Vec<f32> {
    (0..n).map(|i| dq4((c[i / 2] >> (4 * (i % 2))) & 15)).collect()
}

pub fn pack_prob(p: &[f32]) -> Vec<u8> {
    p.iter().map(|&x| if x.is_nan() { 0 } else { (x.clamp(0.0, 1.0) * 255.0).round() as u8 }).collect()
}

pub fn unpack_prob(c: &[u8]) -> Vec<f32> {
    c.iter().map(|&x| x as f32 / 255.0).collect()
}

/// Squared Pearson correlation of two equal-length series, skipping NaN pairs.
pub fn r2(a: &[f32], b: &[f32]) -> f64 {
    let (mut n, mut sa, mut sb, mut saa, mut sbb, mut sab) = (0f64, 0f64, 0f64, 0f64, 0f64, 0f64);
    for (&x, &y) in a.iter().zip(b) {
        if x.is_nan() || y.is_nan() {
            continue;
        }
        let (x, y) = (x as f64, y as f64);
        n += 1.0;
        sa += x;
        sb += y;
        saa += x * x;
        sbb += y * y;
        sab += x * y;
    }
    let cov = sab - sa * sb / n;
    let va = saa - sa * sa / n;
    let vb = sbb - sb * sb / n;
    if va <= 0.0 || vb <= 0.0 {
        return f64::NAN;
    }
    cov * cov / (va * vb)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_points_and_none() {
        for d in [0.0, 1.0, 2.0] {
            assert_eq!(dq8(q8(d)), d);
            assert_eq!(dq4(q4(d)), d);
        }
        assert!(dq8(q8(f32::NAN)).is_nan());
        let v = [0.0, 0.3, f32::NAN, 1.9, 2.0];
        let back = unpack4(&pack4(&v), v.len());
        assert!(back[2].is_nan());
        assert!((back[1] - 0.3).abs() <= 0.5 / 7.0 + 1e-6);
        assert!(unpack8(&pack8(&v)).iter().zip(&v).all(|(a, b)| a.is_nan() && b.is_nan() || (a - b).abs() <= 0.5 / 127.0 + 1e-6));
    }
}
