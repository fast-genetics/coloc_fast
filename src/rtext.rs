// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! What R does with text on the way to a result of coloc: the order it gives to names
//! (`order()` of character vectors, which `merge()` uses), and numbers written as text
//! (`as.character()`, `format()`).
//!
//! PROVISIONAL PLACE: these routines are of R, not of coloc, and other tools need them; they
//! are to move to fast_core (fast-genetics/skills, issue 7, question 1).
use std::cmp::Ordering;

/// The 95 printable ASCII characters in the order R gives them on the pinned platform (R 4.3.3
/// with ICU, any UTF-8 locale; `sort()` of the single characters, tests/golden/collate). A
/// letter and its capital have the same place at the first level.
const ORDER: &str = " _-,;:!?.'\"()[]{}@*/\\&#%`^+<=>|~$0123456789aAbBcCdDeEfFgGhHiIjJkKlLmMnNoOpPqQrRsStTuUvVwWxXyYzZ";

fn weights() -> &'static [(u8, u8); 128] {
    static W: std::sync::OnceLock<[(u8, u8); 128]> = std::sync::OnceLock::new();
    W.get_or_init(|| {
        let mut w = [(0u8, 0u8); 128];
        let mut rank = 10u8;
        for c in ORDER.bytes() {
            if c.is_ascii_uppercase() { w[c as usize] = (w[c.to_ascii_lowercase() as usize].0, 1); }
            else { rank += 1; w[c as usize] = (rank, 0); }
        }
        // white space other than the blank sorts before it, in the order of the code points
        for (i, c) in [9u8, 10, 11, 12, 13].iter().enumerate() { w[*c as usize] = (1 + i as u8, 0); }
        w
    })
}

/// Whether `collate` knows every character of the name.
pub fn collatable(s: &str) -> bool { s.bytes().all(|c| c < 128 && weights()[c as usize].0 != 0) }

/// The order of two names as R's `order()` gives it: first by the characters without regard
/// to case, then, for names equal so far, lower case before upper case at the first place
/// where they differ. For names of ASCII characters; `collatable` says whether both are.
pub fn collate(a: &str, b: &str) -> Ordering {
    let w = weights();
    let (x, y) = (a.as_bytes(), b.as_bytes());
    for (p, q) in x.iter().zip(y) {
        let o = w[(*p & 127) as usize].0.cmp(&w[(*q & 127) as usize].0);
        if o != Ordering::Equal { return o; }
    }
    if x.len() != y.len() { return x.len().cmp(&y.len()); }
    for (p, q) in x.iter().zip(y) {
        let o = w[(*p & 127) as usize].1.cmp(&w[(*q & 127) as usize].1);
        if o != Ordering::Equal { return o; }
    }
    Ordering::Equal
}

/// A key whose order as bytes is the order `collate` gives to the names: the first-level
/// weights, a zero, then the case marks. Sorting many names by such keys is quicker than
/// comparing them pair by pair. For names of which `collatable` is true.
pub fn sort_key(s: &str) -> Vec<u8> {
    let w = weights();
    let mut k = Vec::with_capacity(2 * s.len() + 1);
    k.extend(s.bytes().map(|c| w[(c & 127) as usize].0));
    k.push(0);
    k.extend(s.bytes().map(|c| w[(c & 127) as usize].1));
    k
}

/// A double as R writes it with at most `digits` significant digits: `as.character(x)` is
/// `format_r(x, 15)`, and `format(x, digits = 5)` of one number is `format_r(x, 5)`. Fixed
/// notation unless the scientific one is shorter.
pub fn format_r(x: f64, digits: usize) -> String {
    if x.is_nan() { return if fast_base::is_na(x) { "NA".into() } else { "NaN".into() }; }
    if x.is_infinite() { return if x > 0.0 { "Inf".into() } else { "-Inf".into() }; }
    if x == 0.0 { return "0".into(); }
    let s = format!("{:.*e}", digits - 1, x.abs());
    let (mant, exp) = s.split_once('e').unwrap();
    let e: i32 = exp.parse().unwrap();
    let mut d: String = mant.chars().filter(|c| *c != '.').collect();
    while d.len() > 1 && d.ends_with('0') { d.pop(); }
    let nsig = d.len() as i32;
    let neg = if x < 0.0 { "-" } else { "" };
    let fixed_width = if e >= 0 { (e + 1) + if nsig > e + 1 { nsig - e } else { 0 } } else { 1 - e + nsig };
    let sci_width = (if nsig > 1 { nsig + 1 } else { 1 }) + if e.abs() >= 100 { 5 } else { 4 };
    if fixed_width <= sci_width {
        if e >= 0 {
            let int_len = (e + 1) as usize;
            if d.len() <= int_len { format!("{neg}{d}{}", "0".repeat(int_len - d.len())) }
            else { format!("{neg}{}.{}", &d[..int_len], &d[int_len..]) }
        } else {
            format!("{neg}0.{}{d}", "0".repeat((-e - 1) as usize))
        }
    } else {
        let m = if d.len() > 1 { format!("{}.{}", &d[..1], &d[1..]) } else { d.clone() };
        format!("{neg}{m}e{}{:02}", if e < 0 { "-" } else { "+" }, e.abs())
    }
}
