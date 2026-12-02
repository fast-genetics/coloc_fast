// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! The numbers of `sensitivity()` of coloc 5.2.3 (R/sensitivity.R): the five posterior
//! probabilities again for a hundred values of p12 between p1 * p2 and p1, and whether each
//! passes a rule such as "H4 > 0.5". The plots are not made.
use fast_base::{Frame, Value};
use fast_libm::Glibc;
use fast_rlib::nmath::r_pow;
use fast_rstats::linalg::Matrix;
use fast_rstats::stats::density::seq_len_out;
use fast_rstats::stats::row_sums;

/// `log10(x)` of glibc (sysdeps/ieee754/dbl-64/e_log10.c), which R calls: built on its `log`.
/// PROVISIONAL PLACE: a function of the C library, to move to fast_core with the others.
pub fn log10(x: f64) -> f64 {
    const TWO54: f64 = 1.80143985094819840000e+16;
    const IVLN10: f64 = 4.34294481903251816668e-01;
    const LOG10_2HI: f64 = 3.01029995663611771306e-01;
    const LOG10_2LO: f64 = 3.69423907715893078616e-13;
    let mut x = x;
    let mut hx = x.to_bits() as i64;
    let mut k: i64 = 0;
    if hx < 0x0010_0000_0000_0000 {
        if hx & 0x7fff_ffff_ffff_ffff == 0 { return -TWO54 / x.abs(); }
        if hx < 0 { return (x - x) / (x - x); }
        k -= 54;
        x *= TWO54;
        hx = x.to_bits() as i64;
    }
    if hx >= 0x7ff0_0000_0000_0000 { return x + x; }
    k += (hx >> 52) - 1023;
    let i = ((k as u64) & 0x8000_0000_0000_0000) >> 63;
    let hx = (hx & 0x000f_ffff_ffff_ffff) | ((0x3ff - i as i64) << 52);
    let y = (k + i as i64) as f64;
    let x = f64::from_bits(hx as u64);
    let z = y * LOG10_2LO + IVLN10 * x.glibc_ln();
    z + y * LOG10_2HI
}

/// A rule over H0 to H4: numbers, + - * /, comparisons, & and |, parentheses.
#[derive(Debug, Clone)]
enum Expr { Num(f64), H(usize), Neg(Box<Expr>), Bin(u8, Box<Expr>, Box<Expr>) }
#[derive(Clone, Copy)]
enum V { Num(f64), Lgl(Option<bool>) }
struct Parser<'a> { s: &'a [u8], i: usize }
impl Parser<'_> {
    fn ws(&mut self) { while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() { self.i += 1; } }
    fn eat(&mut self, t: &str) -> bool { self.ws(); if self.s[self.i..].starts_with(t.as_bytes()) { self.i += t.len(); true } else { false } }
    fn or(&mut self) -> Result<Expr, String> {
        let mut a = self.and()?;
        loop { if self.eat("||") || self.eat("|") { a = Expr::Bin(b'|', Box::new(a), Box::new(self.and()?)); } else { return Ok(a); } }
    }
    fn and(&mut self) -> Result<Expr, String> {
        let mut a = self.cmp()?;
        loop { if self.eat("&&") || self.eat("&") { a = Expr::Bin(b'&', Box::new(a), Box::new(self.cmp()?)); } else { return Ok(a); } }
    }
    fn cmp(&mut self) -> Result<Expr, String> {
        let a = self.sum()?;
        for (t, op) in [(">=", b'G'), ("<=", b'L'), ("==", b'='), ("!=", b'!'), (">", b'>'), ("<", b'<')] {
            if self.eat(t) { return Ok(Expr::Bin(op, Box::new(a), Box::new(self.sum()?))); }
        }
        Ok(a)
    }
    fn sum(&mut self) -> Result<Expr, String> {
        let mut a = self.prod()?;
        loop {
            if self.eat("+") { a = Expr::Bin(b'+', Box::new(a), Box::new(self.prod()?)); }
            else if self.eat("-") { a = Expr::Bin(b'-', Box::new(a), Box::new(self.prod()?)); }
            else { return Ok(a); }
        }
    }
    fn prod(&mut self) -> Result<Expr, String> {
        let mut a = self.unary()?;
        loop {
            if self.eat("*") { a = Expr::Bin(b'*', Box::new(a), Box::new(self.unary()?)); }
            else if self.eat("/") { a = Expr::Bin(b'/', Box::new(a), Box::new(self.unary()?)); }
            else { return Ok(a); }
        }
    }
    fn unary(&mut self) -> Result<Expr, String> {
        if self.eat("-") { return Ok(Expr::Neg(Box::new(self.unary()?))); }
        if self.eat("(") { let e = self.or()?; if !self.eat(")") { return Err("the rule has an unclosed parenthesis".into()); } return Ok(e); }
        self.ws();
        let rest = &self.s[self.i..];
        for (name, len) in [("PP.H", 9usize), ("H", 2usize)] {
            if rest.starts_with(name.as_bytes()) && rest.len() >= name.len() + 1 && (b'0'..=b'4').contains(&rest[name.len()]) && (len == 2 || rest[name.len() + 1..].starts_with(b".abf")) {
                self.i += len;
                return Ok(Expr::H((rest[name.len()] - b'0') as usize));
            }
        }
        let n = rest.iter().take_while(|c| c.is_ascii_digit() || matches!(**c, b'.' | b'e' | b'E')).count();
        let mut n = n;
        // a sign may follow an exponent mark
        if n > 0 && matches!(rest[n - 1], b'e' | b'E') && n < rest.len() && matches!(rest[n], b'+' | b'-') { n += 1 + rest[n + 1..].iter().take_while(|c| c.is_ascii_digit()).count(); }
        let text = std::str::from_utf8(&rest[..n]).unwrap_or("");
        match text.parse::<f64>() { Ok(v) if n > 0 => { self.i += n; Ok(Expr::Num(v)) } _ => Err(format!("the rule is not understood at '{}': it may hold H0 to H4, numbers, + - * /, comparisons, & and |", String::from_utf8_lossy(rest))) }
    }
}
fn eval(e: &Expr, h: &[f64; 5]) -> V {
    let num = |v: V| match v { V::Num(x) => x, V::Lgl(Some(b)) => b as u8 as f64, V::Lgl(None) => f64::NAN };
    let lgl = |v: V| match v { V::Lgl(b) => b, V::Num(x) => if x.is_nan() { None } else { Some(x != 0.0) } };
    match e {
        Expr::Num(x) => V::Num(*x),
        Expr::H(k) => V::Num(h[*k]),
        Expr::Neg(a) => V::Num(-num(eval(a, h))),
        Expr::Bin(op, a, b) => {
            let (x, y) = (eval(a, h), eval(b, h));
            match op {
                b'+' => V::Num(num(x) + num(y)), b'-' => V::Num(num(x) - num(y)), b'*' => V::Num(num(x) * num(y)), b'/' => V::Num(num(x) / num(y)),
                b'&' => V::Lgl(match (lgl(x), lgl(y)) { (Some(false), _) | (_, Some(false)) => Some(false), (Some(true), Some(true)) => Some(true), _ => None }),
                b'|' => V::Lgl(match (lgl(x), lgl(y)) { (Some(true), _) | (_, Some(true)) => Some(true), (Some(false), Some(false)) => Some(false), _ => None }),
                _ => {
                    let (p, q) = (num(x), num(y));
                    if p.is_nan() || q.is_nan() { return V::Lgl(None); }
                    V::Lgl(Some(match op { b'>' => p > q, b'<' => p < q, b'G' => p >= q, b'L' => p <= q, b'=' => p == q, _ => p != q }))
                }
            }
        }
    }
}

/// `prior.snp2hyp(nsnp, p12, p1, p2)`: the prior of H0 to H4 per value of p12, one row each; None where R returns NULL.
fn prior_snp2hyp(nsnp: f64, p12: &[f64], p1: f64, p2: f64) -> Option<Matrix> {
    if p12.iter().any(|&p| p < p1 * p2) || p12.iter().any(|&p| p > p1) || p12.iter().any(|&p| p > p2) { return None; }
    let n = p12.len();
    let mut tmp = Matrix::zeros(n, 4);
    for i in 0..n { tmp.data[i] = nsnp * p1; tmp.data[n + i] = nsnp * p2; tmp.data[2 * n + i] = nsnp * (nsnp - 1.0) * p1 * p2; tmp.data[3 * n + i] = nsnp * p12[i]; }
    let rs = row_sums(&tmp, false);
    let mut out = Matrix::zeros(n, 5);
    for i in 0..n { out.data[i] = 1.0 - rs[i]; for c in 0..4 { out.data[(c + 1) * n + i] = tmp.data[c * n + i]; } }
    Some(out)
}

/// `sensitivity(obj, rule, npoints, doplot = FALSE)` for the result of coloc.abf: `summary` is
/// nsnps and the five posteriors, `priors` p1, p2 and p12.
/// `as_original`: the grid of p12 exactly as coloc 5.2.3 makes it. It ends at min(p1, p1), and
/// its first value, 10^log10(p1 * p2), can fall just below p1 * p2, in which case the original
/// stops ("non-numeric matrix extent"). Otherwise the grid ends at min(p1, p2) and its two
/// ends are those numbers themselves.
pub fn sensitivity(summary: &[f64], priors: &[f64], rule: &str, npoints: usize, as_original: bool) -> Result<Value, String> {
    if rule.is_empty() { return Err("please supply a rule to define colocalisation, eg 'H4 > thr' where thr is some probability of H4 that you accept as colocalisation".into()); }
    let mut ps = Parser { s: rule.as_bytes(), i: 0 };
    let expr = ps.or()?;
    ps.ws();
    if ps.i != rule.len() { return Err(format!("the rule is not understood at '{}'", &rule[ps.i..])); }
    let (p1, p2, p12) = (priors[0], priors[1], priors[2]);
    let pp = [summary[1], summary[2], summary[3], summary[4], summary[5]];
    if let V::Lgl(None) = eval(&expr, &pp) { return Err("missing value where TRUE/FALSE needed".into()); }
    // the original has min(p1, p1) here
    let top = if as_original || p1 < p2 { p1 } else { p2 };
    let mut testp12: Vec<f64> = seq_len_out(log10(p1 * p2), log10(top), npoints).iter().map(|&e| r_pow(10.0, e)).collect();
    if !as_original && npoints > 0 { testp12[0] = p1 * p2; if npoints > 1 { testp12[npoints - 1] = top; } }
    let pr1 = prior_snp2hyp(summary[0], &testp12, p1, p2).ok_or("non-numeric matrix extent")?;
    let pr0 = prior_snp2hyp(summary[0], &[p12], p1, p2).ok_or("'data' must be of a vector type, was 'NULL'")?;
    let n = testp12.len();
    let mut newpp = Matrix::zeros(n, 5);
    for h in 0..5 { for i in 0..n { newpp.data[h * n + i] = pp[h] * pr1.data[h * n + i] / pr0.data[h]; } }
    let rs = row_sums(&newpp, false);
    let mut f = Frame::new();
    let mut pass = Vec::with_capacity(n);
    for h in 0..5 { f.push(format!("PP.H{h}.abf"), Value::dbl((0..n).map(|i| newpp.data[h * n + i] / rs[i]).collect())); }
    for i in 0..n {
        let row: [f64; 5] = std::array::from_fn(|h| newpp.data[h * n + i] / rs[i]);
        pass.push(match eval(&expr, &row) { V::Lgl(b) => b, V::Num(x) => if x.is_nan() { None } else { Some(x != 0.0) } });
    }
    f.push("p12", Value::dbl(testp12));
    f.push("pass", Value::Lgl(pass, None));
    Ok(Value::Frame(f))
}

/// Against the system's log10 where the system library is glibc 2.28 or newer (see fast_core's fast_libm).
#[cfg(all(test, target_os = "linux", target_env = "gnu"))]
mod tests {
    extern "C" { fn log10(x: f64) -> f64; fn gnu_get_libc_version() -> *const std::ffi::c_char; }
    #[test]
    fn log10_has_the_bits_of_glibc() {
        let v = unsafe { std::ffi::CStr::from_ptr(gnu_get_libc_version()) }.to_string_lossy().into_owned();
        let minor: u32 = v.split('.').nth(1).and_then(|m| m.parse().ok()).unwrap_or(0);
        if minor < 28 { eprintln!("glibc {v}: not the reference library, comparison skipped"); return; }
        let mut s = 0x243f6a8885a308d3u64;
        let mut next = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s };
        for k in 0..3_000_000u32 {
            let x = match k % 3 { 0 => f64::from_bits(next() >> 1), 1 => (next() >> 11) as f64 / (1u64 << 53) as f64 * 1e-3, _ => f64::from_bits(next() >> 12) };
            let (a, b) = (super::log10(x), unsafe { log10(x) });
            assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "log10({x:e}): {a:e} against {b:e}");
        }
        for x in [0.0, -0.0, 1.0, 10.0, 1e-8, 1e-9, f64::INFINITY, f64::NAN, -1.0, 5e-324] {
            let (a, b) = (super::log10(x), unsafe { log10(x) });
            assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "log10({x:e})");
        }
    }
}
