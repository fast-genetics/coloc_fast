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
fn scale_pow10(acc: u64, k: i32) -> f64 {
    let (ten, mut p) = (F80::from_f64(10.0), F80::from_f64(1.0));
    for _ in 0..k.unsigned_abs() { p = p.mul(ten); }
    (if k > 0 { from_u64(acc).div(p) } else { from_u64(acc).mul(p) }).to_f64()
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
    let r = scale_pow10(acc, -e);
    if neg { -r } else { r }
}
/// The double nearest to the decimal text. NaN for "NA", an empty field and anything not a number.
pub fn parse_exact(s: &str) -> f64 {
    match s { "NA" | "NaN" | "nan" | "" | "." => f64::NAN, _ => s.parse::<f64>().unwrap_or(f64::NAN) }
}
