// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast), taken from susie_fast. See LICENSE and THIRD_PARTY.md.
//! Decimal text to a double as data.table::fread does it, which is not always the nearest
//! double: up to 18 significant digits go into a 64-bit integer, then ONE long-double division
//! (or multiplication) by a power of ten, rounded to double. The exact mode reads numbers this
//! way because the R pipeline it reproduces reads its tables with fread.
use fast_base::f80::F80;

fn from_u64(x: u64) -> F80 {
    F80::from_f64((x >> 32) as f64).mul(F80::from_f64(4294967296.0)).add(F80::from_f64((x & 0xFFFF_FFFF) as f64))
}
/// The powers of ten up to 10^27, each exact in the 64-bit significand of a long double.
fn pow10(k: usize) -> F80 {
    static P: std::sync::OnceLock<[F80; 28]> = std::sync::OnceLock::new();
    P.get_or_init(|| { let mut p = [F80::from_f64(1.0); 28]; for i in 1..28 { p[i] = p[i - 1].mul(F80::from_f64(10.0)); } p })[k]
}
pub fn scale_pow10(acc: u64, k: i32) -> f64 {
    let p = pow10(k.unsigned_abs() as usize);
    (if k > 0 { from_u64(acc).div(p) } else { from_u64(acc).mul(p) }).to_f64()
}

/// `scale_pow10` in double arithmetic when that is certain to give the same double. The long
/// double result is the exact quotient (or product) rounded to 64 bits and then to 53; the
/// two roundings together differ from one rounding to 53 bits only when the exact value is
/// within 2^-11 of a unit in the last place from the middle between two doubles. The
/// remainder of the double operation, which a fused multiply-add gives exactly, says how far
/// the exact value is from the double; unless that is close to half a unit, the double is the
/// answer. Otherwise None, and the long-double route decides.
pub fn quick(acc: u64, k: i32) -> Option<f64> {
    const P: [f64; 23] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22];
    let a = k.unsigned_abs() as usize;
    if acc >= (1u64 << 53) || a > 22 { return None; }
    if acc == 0 { return Some(0.0); }
    let x = acc as f64;
    let (r, err) = if k > 0 {
        let q = x / P[a];
        (q, (q.mul_add(-P[a], x) / P[a]).abs())          // |exact - q|, to a relative accuracy far better than needed
    } else {
        let q = x * P[a];
        (q, x.mul_add(P[a], -q).abs())
    };
    if !r.is_normal() { return None; }
    let ulp = f64::from_bits(r.to_bits() + 1) - r;
    let half = 0.5 * ulp;
    // also away from the half unit below a power of two, where the unit is half as large
    if (err - half).abs() <= ulp / 256.0 || (err - 0.5 * half).abs() <= ulp / 256.0 { return None; }
    Some(r)
}

/// What fread makes of a numeric field. NaN for "NA", an empty field and anything not a number.
pub fn parse_fread(s: &str) -> f64 {
    let b = s.as_bytes();
    let mut i = 0;
    let neg = if i < b.len() && (b[i] == b'-' || b[i] == b'+') { i += 1; b[i - 1] == b'-' } else { false };
    let start = i;
    let (mut acc, mut e, mut sf) = (0u64, 0i32, 18i32);
    while i < b.len() && b[i] == b'0' { i += 1; }
    while i < b.len() && b[i].is_ascii_digit() && sf > 0 { acc = 10 * acc + (b[i] - b'0') as u64; sf -= 1; i += 1; }
    if sf == 0 { while i < b.len() && b[i].is_ascii_digit() { i += 1; e += 1; } }
    let mut any = i > start;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        if acc == 0 { while i < b.len() && b[i] == b'0' { i += 1; e -= 1; any = true; } }
        while i < b.len() && b[i].is_ascii_digit() && sf > 0 { acc = 10 * acc + (b[i] - b'0') as u64; sf -= 1; i += 1; e -= 1; any = true; }
        while i < b.len() && b[i].is_ascii_digit() { i += 1; }
    }
    if !any {
        return match s[start..].to_ascii_lowercase().as_str() {
            "inf" | "infinity" => if neg { f64::NEG_INFINITY } else { f64::INFINITY },
            _ => f64::NAN,
        };
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        match s[i + 1..].parse::<i32>() { Ok(x) => { e += x; i = b.len(); } Err(_) => return f64::NAN }
    }
    if i != b.len() { return f64::NAN; }
    if e.abs() > 27 { return s.parse::<f64>().unwrap_or(f64::NAN); }
    let r = match quick(acc, -e) { Some(r) => r, None => scale_pow10(acc, -e) };
    if neg { -r } else { r }
}
/// The double nearest to the decimal text. NaN for "NA", an empty field and anything not a number.
pub fn parse_exact(s: &str) -> f64 {
    match s { "NA" | "NaN" | "nan" | "" | "." => f64::NAN, _ => s.parse::<f64>().unwrap_or(f64::NAN) }
}
