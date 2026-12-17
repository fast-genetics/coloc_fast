// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast), taken from susie_fast. See LICENSE and THIRD_PARTY.md.
//! Decimal text to a double as data.table::fread does it, which is not always the nearest
//! double: up to 18 significant digits go into a 64-bit integer, then a long-double multiplication
//! by a rounded power of ten, rounded again to double. The exact mode reads numbers this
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
    // data.table 1.14.10, fread.c: r *= pow10lookup[e]. For negative
    // exponents the reciprocal is rounded before the multiplication.
    let factor = if k > 0 { F80::from_f64(1.0).div(p) } else { p };
    from_u64(acc).mul(factor).to_f64()
}

/// `scale_pow10` in double arithmetic when that is certain to give the same double. The long
/// double path rounds the scale factor and product to 64 significant bits.
/// Their combined error is less than 2^-10 of a double ULP for normal
/// results. The residual of the double operation (from a fused multiply-add)
/// is used only to exclude values near the midpoint between two doubles.
/// Within 1/256 ULP of a midpoint, use the long-double path.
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
    parse_fread_field(s).unwrap_or_else(|| parse_exact(s))
}
/// fread switches the whole column to character when the power of ten
/// applied to its integer significand falls outside the table of powers.
/// Keep that case separate from a numeric field that rounds to zero.
pub(crate) fn parse_fread_field(s: &str) -> Option<f64> {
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
        return Some(match s[start..].to_ascii_lowercase().as_str() {
            "inf" | "infinity" => if neg { f64::NEG_INFINITY } else { f64::INFINITY },
            _ => f64::NAN,
        });
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        match s[i + 1..].parse::<i32>() { Ok(x) => { e = e.saturating_add(x); i = b.len(); } Err(_) => return Some(f64::NAN) }
    }
    if i != b.len() { return Some(f64::NAN); }
    if !(-350..=350).contains(&e) { return None; }
    if e.abs() > 27 { return Some(parse_exact(s)); }
    let r = match quick(acc, -e) { Some(r) => r, None => scale_pow10(acc, -e) };
    Some(if neg { -r } else { r })
}
/// The double nearest to the decimal text. NaN for "NA", an empty field and anything not a number.
pub fn parse_exact(s: &str) -> f64 {
    match s { "NA" | "NaN" | "nan" | "" | "." => f64::NAN, _ => s.parse::<f64>().unwrap_or(f64::NAN) }
}
