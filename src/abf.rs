// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! `coloc.abf()`, `finemap.abf()` and `check_dataset()` of coloc 5.2.3 (R/claudia.R, R/check.R),
//! operation for operation: the same checks in the same order with the same messages, the
//! same sums in R's long double, the maths functions of the pinned platform, and the rows of
//! the joined table in the order `merge()` gives them.
use fast_rstats::text::{as_character as r_as_character, collatable, collate, format_real};
use fast_base::{is_na, Frame, Value, NA_REAL};
use fast_libm::Glibc;
use fast_rlib::nmath::{pnorm, qnorm};
use fast_rstats::linalg::Matrix;
use fast_rstats::stats::{lm_one_pass, sum};
use std::collections::HashMap;

/// A dataset as coloc takes it: a list of named elements, in the order they were given
/// (the order decides which problem is reported first).
#[derive(Clone, Debug, Default)]
pub struct Dataset {
    pub elems: Vec<(String, Value)>,
    /// The element `LD`, a correlation matrix with the names of its variants; taken as the last
    /// element of the list.
    pub ld: Option<Ld>,
}
/// A square matrix with one name per row and column, row after row.
#[derive(Clone, Debug, Default)]
pub struct Ld {
    pub names: Vec<String>,
    pub m: Vec<f64>,
}
impl Dataset {
    pub fn get(&self, name: &str) -> Option<&Value> { self.elems.iter().find(|(n, _)| n == name).map(|(_, v)| v) }
    pub fn has(&self, name: &str) -> bool { self.get(name).is_some() }
    pub fn set(&mut self, name: &str, v: Value) { self.elems.push((name.to_string(), v)); }
    /// A numeric element as doubles (R's NA for a missing integer); None if absent or not numeric.
    pub fn num(&self, name: &str) -> Option<Vec<f64>> {
        match self.get(name)? {
            Value::Dbl(v, _) => Some(v.clone()),
            Value::Int(v, _) => Some(v.iter().map(|x| x.map(|i| i as f64).unwrap_or(NA_REAL)).collect()),
            _ => None,
        }
    }
    fn text(&self, name: &str) -> Option<String> {
        match self.get(name)? { Value::Str(v, _) => v.first().cloned().flatten(), _ => None }
    }
    fn scalar(&self, name: &str) -> Option<f64> { self.num(name).and_then(|v| v.first().copied()) }
}

const RECOGNISED: [&str; 11] = ["beta", "varbeta", "pvalues", "MAF", "snp", "position", "N", "type", "s", "sdY", "LD"];
const NA_IN_IF: &str = "missing value where TRUE/FALSE needed";

fn any_na(v: &Value) -> bool {
    match v {
        Value::Dbl(x, _) => x.iter().any(|a| a.is_nan()),
        Value::Int(x, _) => x.iter().any(|a| a.is_none()),
        Value::Lgl(x, _) => x.iter().any(|a| a.is_none()),
        Value::Str(x, _) => x.iter().any(|a| a.is_none()),
        _ => false,
    }
}
/// The elements of a vector as R's `as.character` gives them.
fn as_character(v: &Value) -> Vec<String> {
    match v {
        Value::Str(x, _) => x.iter().map(|s| s.clone().unwrap_or_else(|| "NA".into())).collect(),
        Value::Int(x, _) => x.iter().map(|s| s.map(|i| i.to_string()).unwrap_or_else(|| "NA".into())).collect(),
        Value::Dbl(x, _) => x.iter().map(|&s| r_as_character(s)).collect(),
        Value::Lgl(x, _) => x.iter().map(|s| match s { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() }).collect(),
        _ => Vec::new(),
    }
}
/// `x > y` as R's `if` needs it: an error when the comparison is NA.
fn gt(x: f64, y: f64) -> Result<bool, String> { if x.is_nan() || y.is_nan() { Err(NA_IN_IF.into()) } else { Ok(x > y) } }
/// R's `min(x)` of doubles without NA handling: NA wins over NaN, either wins over numbers.
fn rmin(x: &[f64], w: &mut Vec<String>) -> f64 {
    if x.is_empty() { w.push("no non-missing arguments to min; returning Inf".into()); return f64::INFINITY; }
    let (mut m, mut nan, mut na) = (f64::INFINITY, false, false);
    for &v in x { if is_na(v) { na = true } else if v.is_nan() { nan = true } else if v < m { m = v } }
    if na { NA_REAL } else if nan { f64::NAN } else { m }
}
fn rmax(x: &[f64]) -> f64 {
    let (mut m, mut nan, mut na) = (f64::NEG_INFINITY, false, false);
    for &v in x { if is_na(v) { na = true } else if v.is_nan() { nan = true } else if v > m { m = v } }
    if na { NA_REAL } else if nan { f64::NAN } else { m }
}

/// `check_dataset(d, suffix)`: stops at the first problem, as the original does.
pub fn check_dataset(d: &Dataset, suffix: &str, w: &mut Vec<String>) -> Result<(), String> { check_dataset_req(d, suffix, &["type", "snp"], w) }
/// `check_dataset(d, suffix, req)`: `req` names the elements that must be there (`runsusie` asks for others).
pub fn check_dataset_req(d: &Dataset, suffix: &str, req: &[&str], w: &mut Vec<String>) -> Result<(), String> {
    let mut nd: Vec<&str> = d.elems.iter().map(|(n, _)| n.as_str()).filter(|n| RECOGNISED.contains(n)).collect();
    if d.ld.is_some() { nd.push("LD"); }
    let has = |n: &str| nd.contains(&n);
    let missing: Vec<&str> = req.iter().copied().filter(|r| !has(r)).collect();
    if !missing.is_empty() { return Err(format!("dataset {suffix}: missing required element(s) {}", missing.join(", "))); }
    for v in &nd {
        let na = if *v == "LD" { d.ld.as_ref().unwrap().m.iter().any(|x| x.is_nan()) } else { any_na(d.get(v).unwrap()) };
        if na { return Err(format!("dataset {suffix}: {v} contains missing values")); }
    }
    if !has("type") { return Err("argument is of length zero".into()); }
    let ty = d.text("type").unwrap_or_default();
    if ty != "quant" && ty != "cc" { return Err(format!("dataset {suffix}: type must be quant or cc")); }
    let snp = as_character(d.get("snp").unwrap());
    let mut seen = std::collections::HashSet::with_capacity(snp.len());
    if snp.iter().any(|s| !seen.insert(s.as_str())) { return Err(format!("dataset {suffix}: duplicated snps found")); }
    if has("MAF") {
        let ok = d.num("MAF").map(|m| !m.iter().any(|&x| x.is_nan() || x <= 0.0 || x >= 1.0)).unwrap_or(false);
        if !ok { return Err(format!("dataset {suffix}: MAF should be a numeric, strictly >0 & <1")); }
    }
    let mut len: Option<usize> = None;
    for v in nd.iter().filter(|v| ["pvalues", "MAF", "beta", "varbeta", "snp", "position"].contains(v)) {
        let l = d.get(v).unwrap().len();
        match len { None => len = Some(l), Some(k) if k != l => return Err(format!("dataset {suffix}: lengths of inputs don't match: ")), _ => {} }
    }
    if has("s") {
        let ok = d.scalar("s").map(|s| !(s <= 0.0 || s >= 1.0)).unwrap_or(false);
        if !ok { return Err(format!("dataset {suffix}: s must be between 0 and 1")); }
    }
    let p: Vec<f64> = if !has("beta") || !has("varbeta") {
        if !has("pvalues") || !has("MAF") { return Err(format!("dataset {suffix}: require p values and MAF if beta, varbeta are unavailable")); }
        let pv = d.num("pvalues").ok_or_else(|| "non-numeric argument to binary operator".to_string())?;
        if pv.iter().any(|&x| x <= 0.0) { return Err("pvalues should not be negative or exactly 0".into()); }
        if ty == "cc" && !has("s") { return Err(format!("dataset {suffix}: require, s, proportion of samples who are cases, if beta, varbeta are unavailable")); }
        if !has("N") || d.num("N").map(|n| n.iter().any(|&x| x <= 0.0)).unwrap_or(true) { return Err(format!("dataset {suffix}: sample size N <=0 or not set")); }
        pv
    } else {
        let (b, v) = (d.num("beta").unwrap_or_default(), d.num("varbeta").unwrap_or_default());
        if v.iter().any(|&x| x < 0.0) { w.push("NaNs produced".into()); }
        b.iter().zip(&v).map(|(&b, &v)| pnorm(-(b / v.sqrt()).abs(), 0.0, 1.0, true, false) * 2.0).collect()
    };
    let minp = rmin(&p, w);
    if gt(minp, 1e-6)? {
        w.push(format!("minimum p value is: {}\nIf this is what you expected, this is not a problem.\nIf this is not as small as you expected, please check you supplied var(beta) and not sd(beta) for the varbeta argument. If that's not the explanation, please check the 02_data vignette.", format_real(minp, 5)));
    }
    if ty == "quant" && !has("sdY") && !(has("MAF") && has("N")) {
        return Err(format!("dataset {suffix}: must give sdY for type quant, or, if sdY unknown, MAF and N so it can be estimated"));
    }
    if let Some(ld) = &d.ld {
        let cols: std::collections::HashSet<&str> = ld.names.iter().map(|s| s.as_str()).collect();
        if snp.iter().any(|s| !cols.contains(s.as_str())) { return Err("colnames in LD do not contain all SNPs".into()); }
    }
    Ok(())
}

/// `logsum(x)`: log(sum(exp(x))) without overflow; the sum is R's, in long double.
pub fn logsum(x: &[f64]) -> f64 {
    let m = rmax(x);
    let e: Vec<f64> = x.iter().map(|&v| (v - m).glibc_exp()).collect();
    m + sum(&e, false).glibc_ln()
}
/// `logdiff(x, y)`: log(exp(x) - exp(y)).
pub fn logdiff(x: f64, y: f64) -> f64 {
    let m = rmax(&[x, y]);
    m + ((x - m).glibc_exp() - (y - m).glibc_exp()).glibc_ln()
}
/// `combine.abf(l1, l2, p1, p2, p12)`: the posterior probabilities of H0 to H4.
pub fn combine_abf(l1: &[f64], l2: &[f64], p1: f64, p2: f64, p12: f64) -> [f64; 5] {
    let lsum: Vec<f64> = l1.iter().zip(l2).map(|(a, b)| a + b).collect();
    let (s1, s2) = (logsum(l1), logsum(l2));
    let all = [0.0, p1.glibc_ln() + s1, p2.glibc_ln() + s2, p1.glibc_ln() + p2.glibc_ln() + logdiff(s1 + s2, logsum(&lsum)), p12.glibc_ln() + logsum(&lsum)];
    let denom = logsum(&all);
    let mut pp = [0.0; 5];
    for (o, a) in pp.iter_mut().zip(all) { *o = (a - denom).glibc_exp(); }
    pp
}
/// `adjust_prior(p, nsnps, suffix)`.
pub fn adjust_prior(p: f64, nsnps: usize, suffix: &str, w: &mut Vec<String>) -> f64 {
    if nsnps as f64 * p >= 1.0 {
        w.push(format!("p{suffix} * nsnps >= 1, setting p{suffix}=1/(nsnps + 1)"));
        1.0 / (nsnps as f64 + 1.0)
    } else { p }
}
/// `sdY.est(vbeta, maf, n)`: the regression of 2 n maf (1 - maf) on 1 / var(beta), through the origin.
fn sdy_est(vbeta: &[f64], maf: &[f64], n: &[f64], w: &mut Vec<String>) -> Result<f64, String> {
    w.push("estimating sdY from maf and varbeta, please directly supply sdY if known".into());
    let len = vbeta.len().max(maf.len()).max(n.len());
    if vbeta.is_empty() || maf.is_empty() || n.is_empty() { return Err("0 (non-NA) cases".into()); }
    let oneover: Vec<f64> = vbeta.iter().map(|v| 1.0 / v).collect();
    let nvx: Vec<f64> = (0..len).map(|i| 2.0 * n[i % n.len()] * maf[i % maf.len()] * (1.0 - maf[i % maf.len()])).collect();
    let m = lm_one_pass(&Matrix::new(oneover.len(), 1, oneover), &nvx, None, false)?;      // lm, bit for bit, without its search of the dropped rows
    let cf = m.coefficients[0];
    if cf.is_nan() { return Err(NA_IN_IF.into()); }
    if cf < 0.0 { return Err("estimated sdY is negative - this can happen with small datasets, or those with errors.  A reasonable estimate of sdY is required to continue.".into()); }
    Ok(cf.sqrt())
}
fn recycle(v: &Value, n: usize) -> Value {
    match v {
        Value::Dbl(x, _) if !x.is_empty() => Value::dbl((0..n).map(|i| x[i % x.len()]).collect()),
        Value::Int(x, _) if !x.is_empty() => Value::Int((0..n).map(|i| x[i % x.len()]).collect(), None),
        other => other.clone(),
    }
}

/// `process.dataset(d, suffix)`: the table of V, z, r and the log approximate Bayes factor per variant.
pub fn process_dataset(d: &Dataset, suffix: &str, w: &mut Vec<String>) -> Result<Frame, String> {
    let ty = d.text("type").unwrap_or_default();
    let quant = ty == "quant";
    let name = |n: &str| format!("{n}.{suffix}");
    let mut df = Frame::new();
    let abf = |z: &[f64], v: &[f64], sd_prior: f64| -> (Vec<f64>, Vec<f64>) {
        let sp2 = sd_prior * sd_prior;
        let r: Vec<f64> = v.iter().map(|&v| sp2 / (sp2 + v)).collect();
        let l: Vec<f64> = r.iter().zip(z).map(|(&r, &z)| 0.5 * ((1.0 - r).glibc_ln() + (r * (z * z)))).collect();
        (r, l)
    };
    if d.has("beta") && d.has("varbeta") {
        let (b, v) = (d.num("beta").unwrap_or_default(), d.num("varbeta").unwrap_or_default());
        let sdy = if quant && !d.has("sdY") {
            sdy_est(&v, &d.num("MAF").unwrap_or_default(), &d.num("N").unwrap_or_default(), w)?
        } else { d.scalar("sdY").unwrap_or(1.0) };
        if v.iter().any(|&x| x < 0.0) { w.push("NaNs produced".into()); }
        let z: Vec<f64> = b.iter().zip(&v).map(|(&b, &v)| b / v.sqrt()).collect();
        let (r, l) = abf(&z, &v, if quant { 0.15 * sdy } else { 0.2 });
        df.push(name("V"), Value::dbl(v)); df.push(name("z"), Value::dbl(z)); df.push(name("r"), Value::dbl(r)); df.push(name("lABF"), Value::dbl(l));
        df.push("snp", Value::str(as_character(d.get("snp").ok_or("replacement has 0 rows")?)));
        if let Some(p) = d.get("position") { df.push("position", p.clone()); }
        return Ok(df);
    }
    if d.has("pvalues") && d.has("MAF") && d.has("N") {
        let (p, f) = (d.num("pvalues").unwrap_or_default(), d.num("MAF").unwrap_or_default());
        let n = p.len();
        let nv = d.num("N").unwrap_or_default();
        let nn = |i: usize| nv[i % nv.len()];
        let v: Vec<f64> = if quant { (0..n).map(|i| 1.0 / (2.0 * nn(i) * f[i] * (1.0 - f[i]))).collect() } else {
            let s = d.scalar("s").unwrap_or(f64::NAN);
            (0..n).map(|i| 1.0 / (2.0 * nn(i) * f[i] * (1.0 - f[i]) * s * (1.0 - s))).collect()
        };
        let z: Vec<f64> = p.iter().map(|&p| qnorm(0.5 * p, 0.0, 1.0, false, false)).collect();
        if z.iter().any(|v| v.is_nan()) { w.push("NaNs produced".into()); }
        let (r, l) = abf(&z, &v, if quant { 0.15 } else { 0.2 });
        df.push(name("pvalues"), d.get("pvalues").unwrap().clone()); df.push(name("MAF"), d.get("MAF").unwrap().clone());
        df.push(name("N"), recycle(d.get("N").unwrap(), n));
        df.push("snp", Value::str(as_character(d.get("snp").ok_or("replacement has 0 rows")?)));
        df.push(name("V"), Value::dbl(v)); df.push(name("z"), Value::dbl(z)); df.push(name("r"), Value::dbl(r)); df.push(name("lABF"), Value::dbl(l));
        if let Some(p) = d.get("position") { df.push("position", p.clone()); }
        return Ok(df);
    }
    Err("Must give, as a minimum, one of:\n(beta, varbeta, type, sdY)\n(beta, varbeta, type, MAF)\n(pvalues, MAF, N, type)".into())
}

fn take(v: &Value, idx: &[usize]) -> Value {
    match v {
        Value::Dbl(x, _) => Value::dbl(idx.iter().map(|&i| x[i]).collect()),
        Value::Int(x, _) => Value::Int(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Lgl(x, _) => Value::Lgl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Str(x, _) => Value::Str(idx.iter().map(|&i| x[i].clone()).collect(), None),
        other => other.clone(),
    }
}
fn dbl(f: &Frame, name: &str) -> Vec<f64> { match f.get(name) { Some(Value::Dbl(v, _)) => v.clone(), _ => Vec::new() } }

/// `merge(df1, df2)` as coloc.abf calls it: the rows whose names (and positions, when both
/// tables have them) are in both tables, sorted by that key as R's `order()` sorts text.
/// Returns the row numbers in the two tables and the key columns.
pub fn merge_rows(df1: &Frame, df2: &Frame, r_order: bool) -> Result<(Vec<usize>, Vec<usize>, Vec<String>), String> {
    let by: Vec<String> = df1.cols.iter().map(|(n, _)| n.clone()).filter(|n| df2.get(n).is_some()).collect();
    let key = |f: &Frame, other: &Frame| -> Vec<String> {
        let parts: Vec<Vec<String>> = by.iter().map(|n| {
            // the two tables are bound before the key is pasted, so an integer column becomes double when the other is
            match (f.get(n).unwrap(), other.get(n).unwrap()) {
                (Value::Int(x, _), Value::Dbl(..)) => x.iter().map(|v| r_as_character(v.map(|i| i as f64).unwrap_or(NA_REAL))).collect(),
                (v, _) => as_character(v),
            }
        }).collect();
        (0..f.nrow()).map(|i| parts.iter().map(|p| p[i].as_str()).collect::<Vec<_>>().join("\r")).collect()
    };
    let (k1, k2) = (key(df1, df2), key(df2, df1));
    let mut at: HashMap<&str, usize> = HashMap::with_capacity(k2.len());
    for (i, k) in k2.iter().enumerate() { at.entry(k.as_str()).or_insert(i); }
    let mut rows: Vec<(usize, usize)> = k1.iter().enumerate().filter_map(|(i, k)| at.get(k.as_str()).map(|&j| (i, j))).collect();
    if r_order {
        if let Some(bad) = rows.iter().map(|&(i, _)| &k1[i]).find(|k| !collatable(k)) {
            return Err(format!("the name '{bad}' has a character outside ASCII: the order R gives to such names is not ported (without --exact the rows stay in the order of the first table and any name will do)"));
        }
        rows.sort_by(|a, b| collate(&k1[a.0], &k1[b.0]));
    }
    Ok((rows.iter().map(|r| r.0).collect(), rows.iter().map(|r| r.1).collect(), by))
}

/// `coloc.abf(dataset1, dataset2, MAF, p1, p2, p12)`. Warnings go to `w` in the order R gives them.
/// `r_order`: the joined rows in the order R's merge() gives them (the exact mode); otherwise in
/// the order of the first dataset, which needs no sorting and no rule for the order of names.
pub fn coloc_abf_ordered(d1: &Dataset, d2: &Dataset, maf: Option<&Value>, p1: f64, p2: f64, p12: f64, r_order: bool, w: &mut Vec<String>) -> Result<Value, String> {
    let (mut d1, mut d2) = (d1.clone(), d2.clone());
    if let Some(m) = maf {
        if !d1.has("MAF") { d1.set("MAF", m.clone()); }
        if !d2.has("MAF") { d2.set("MAF", m.clone()); }
    }
    let (c1, c2) = (prepare(&d1, "1"), prepare(&d2, "2"));
    let (df1, df2) = checked_pair(&c1, &c2, w)?;
    let p1 = adjust_prior(p1, df1.nrow(), "1", w);
    let p2 = adjust_prior(p2, df2.nrow(), "2", w);
    let (i1, i2, by) = merge_rows(df1, df2, r_order)?;
    finish(df1, df2, &i1, &i2, &by, p1, p2, p12, w)
}
/// `coloc.abf()` exactly as the original: the joined rows in the order of merge().
pub fn coloc_abf(d1: &Dataset, d2: &Dataset, maf: Option<&Value>, p1: f64, p2: f64, p12: f64, w: &mut Vec<String>) -> Result<Value, String> {
    coloc_abf_ordered(d1, d2, maf, p1, p2, p12, true, w)
}

/// One dataset after `check_dataset` and `process.dataset`, with what each of them said. A
/// dataset that is paired with many others (a GWAS locus with every gene) is prepared once.
pub struct Prepared {
    pub warn_check: Vec<String>,
    pub err_check: Option<String>,
    pub warn_process: Vec<String>,
    pub df: Result<Frame, String>,
}
/// `check_dataset(d, k)` and, if it passes, `process.dataset(d, "df<k>")`.
pub fn prepare(d: &Dataset, k: &str) -> Prepared {
    let (mut wc, mut wp) = (Vec::new(), Vec::new());
    match check_dataset(d, k, &mut wc) {
        Err(e) => Prepared { warn_check: wc, err_check: Some(e), warn_process: wp, df: Err(String::new()) },
        Ok(()) => { let df = process_dataset(d, &format!("df{k}"), &mut wp); Prepared { warn_check: wc, err_check: None, warn_process: wp, df } }
    }
}
/// The numeric part of a dataset given as effects and their variances with MAF and one N:
/// what the batch command makes for a GWAS locus and for a gene.
pub struct Numeric<'a> {
    pub beta: &'a [f64],
    pub varbeta: &'a [f64],
    pub maf: &'a [f64],
    pub n: f64,
    pub quant: bool,
}
/// `prepare` for a dataset whose elements are, in this order, snp, position, beta, varbeta, MAF,
/// N and type, when the names are known to be unique and neither they nor the positions are
/// missing: the same checks in the same order with the same messages, the same numbers, and
/// no text. The table it returns has the four numeric columns only. The p-values of the
/// check are needed only to say whether the smallest is above 1e-6; when some |z| is 6 or
/// more it is not (2 pnorm(-6) is 2e-9), and they are not computed.
pub fn prepare_numeric(d: &Numeric, k: &str) -> Prepared {
    let (mut wc, mut wp) = (Vec::new(), Vec::new());
    let fail = |wc: Vec<String>, e: String| Prepared { warn_check: wc, err_check: Some(e), warn_process: Vec::new(), df: Err(String::new()) };
    for (name, v) in [("beta", d.beta), ("varbeta", d.varbeta), ("MAF", d.maf), ("N", std::slice::from_ref(&d.n))] {
        if v.iter().any(|x| x.is_nan()) { return fail(wc, format!("dataset {k}: {name} contains missing values")); }
    }
    if d.maf.iter().any(|&x| x <= 0.0 || x >= 1.0) { return fail(wc, format!("dataset {k}: MAF should be a numeric, strictly >0 & <1")); }
    if d.varbeta.iter().any(|&x| x < 0.0) { wc.push("NaNs produced".into()); }
    let z: Vec<f64> = d.beta.iter().zip(d.varbeta).map(|(&b, &v)| b / v.sqrt()).collect();
    let mut big = false;
    let mut odd = z.is_empty();
    for &v in &z { if v.is_nan() { odd = true; } else if v.abs() >= 6.0 { big = true; } }
    if odd || !big {
        let p: Vec<f64> = z.iter().map(|&z| pnorm(-z.abs(), 0.0, 1.0, true, false) * 2.0).collect();
        let minp = rmin(&p, &mut wc);
        match gt(minp, 1e-6) {
            Err(e) => return fail(wc, e),
            Ok(true) => wc.push(format!("minimum p value is: {}\nIf this is what you expected, this is not a problem.\nIf this is not as small as you expected, please check you supplied var(beta) and not sd(beta) for the varbeta argument. If that's not the explanation, please check the 02_data vignette.", format_real(minp, 5))),
            Ok(false) => {}
        }
    }
    let sdy = if d.quant { match sdy_est(d.varbeta, d.maf, std::slice::from_ref(&d.n), &mut wp) { Ok(s) => s, Err(e) => return Prepared { warn_check: wc, err_check: None, warn_process: wp, df: Err(e) } } } else { 1.0 };
    if d.varbeta.iter().any(|&x| x < 0.0) { wp.push("NaNs produced".into()); }
    let sd_prior = if d.quant { 0.15 * sdy } else { 0.2 };
    let sp2 = sd_prior * sd_prior;
    let r: Vec<f64> = d.varbeta.iter().map(|&v| sp2 / (sp2 + v)).collect();
    let l: Vec<f64> = r.iter().zip(&z).map(|(&r, &z)| 0.5 * ((1.0 - r).glibc_ln() + (r * (z * z)))).collect();
    let mut df = Frame::new();
    df.push(format!("V.df{k}"), Value::dbl(d.varbeta.to_vec())); df.push(format!("z.df{k}"), Value::dbl(z)); df.push(format!("r.df{k}"), Value::dbl(r)); df.push(format!("lABF.df{k}"), Value::dbl(l));
    Prepared { warn_check: wc, err_check: None, warn_process: wp, df: Ok(df) }
}
/// The warnings and the first error of the two datasets in the order coloc.abf meets them:
/// both checks, then both tables of Bayes factors.
pub fn checked_pair<'a>(c1: &'a Prepared, c2: &'a Prepared, w: &mut Vec<String>) -> Result<(&'a Frame, &'a Frame), String> {
    w.extend(c1.warn_check.iter().cloned());
    if let Some(e) = &c1.err_check { return Err(e.clone()); }
    w.extend(c2.warn_check.iter().cloned());
    if let Some(e) = &c2.err_check { return Err(e.clone()); }
    w.extend(c1.warn_process.iter().cloned());
    let df1 = c1.df.as_ref().map_err(|e| e.clone())?;
    w.extend(c2.warn_process.iter().cloned());
    let df2 = c2.df.as_ref().map_err(|e| e.clone())?;
    Ok((df1, df2))
}
/// The summary of coloc.abf from the two columns of log Bayes factors of the joined rows:
/// (the number of rows, the five posterior probabilities, the adjusted p12).
pub fn summary_of(l1: &[f64], l2: &[f64], p1: f64, p2: f64, p12: f64, w: &mut Vec<String>) -> Result<([f64; 6], f64), String> {
    let p12 = adjust_prior(p12, l1.len(), "12", w);
    if l1.is_empty() { return Err("dataset1 and dataset2 should contain the same snps in the same order, or should contain snp names through which the common snps can be identified".into()); }
    let pp = combine_abf(l1, l2, p1, p2, p12);
    Ok(([l1.len() as f64, pp[0], pp[1], pp[2], pp[3], pp[4]], p12))
}
/// The rest of coloc.abf once the rows of the two tables that are joined are known (`i1`, `i2`,
/// in the order of the result) with the key columns `by`; `p1` and `p2` are already adjusted.
#[allow(clippy::too_many_arguments)]
pub fn finish(df1: &Frame, df2: &Frame, i1: &[usize], i2: &[usize], by: &[String], p1: f64, p2: f64, p12: f64, w: &mut Vec<String>) -> Result<Value, String> {
    let l1: Vec<f64> = { let l = dbl(df1, "lABF.df1"); i1.iter().map(|&i| l[i]).collect() };
    let l2: Vec<f64> = { let l = dbl(df2, "lABF.df2"); i2.iter().map(|&i| l[i]).collect() };
    let (summary, p12) = summary_of(&l1, &l2, p1, p2, p12, w)?;
    let mut merged = Frame::new();
    for n in by { merged.push(n.clone(), take(df1.get(n).unwrap(), i1)); }
    for (n, v) in &df1.cols { if !by.contains(n) { merged.push(n.clone(), take(v, i1)); } }
    for (n, v) in &df2.cols { if !by.contains(n) { merged.push(n.clone(), take(v, i2)); } }
    let lsum: Vec<f64> = l1.iter().zip(&l2).map(|(a, b)| a + b).collect();
    let denom = logsum(&lsum);
    let pp4: Vec<f64> = lsum.iter().map(|&l| (l - denom).glibc_exp()).collect();
    merged.push("internal.sum.lABF", Value::dbl(lsum));
    merged.push("SNP.PP.H4", Value::dbl(pp4));
    Ok(Value::List(vec![("summary".into(), Value::dbl(summary.to_vec())), ("results".into(), Value::Frame(merged)), ("priors".into(), Value::dbl(vec![p1, p2, p12]))]))
}

/// `finemap.abf(dataset, p1)`: the posterior probability of each variant, and of none, for one trait.
pub fn finemap_abf(d: &Dataset, p1: f64, w: &mut Vec<String>) -> Result<Value, String> {
    check_dataset(d, "", w)?;
    let mut df = process_dataset(d, "", w)?;
    let n = df.nrow();
    let p1 = adjust_prior(p1, n, "1", w);
    for (name, v) in df.cols.iter_mut() {
        match v {
            Value::Dbl(x, _) => x.push(if name == "lABF." { 0.0 } else { NA_REAL }),
            Value::Int(x, _) => x.push(None),
            Value::Lgl(x, _) => x.push(None),
            Value::Str(x, _) => x.push(if name == "snp" { Some("null".into()) } else { None }),
            _ => {}
        }
    }
    let mut prior = vec![p1; n];
    prior.push(1.0 - n as f64 * p1);
    let l = dbl(&df, "lABF.");
    let lp: Vec<f64> = l.iter().zip(&prior).map(|(&l, &p)| l + p.glibc_ln()).collect();
    let denom = logsum(&lp);
    let pp: Vec<f64> = lp.iter().map(|&x| (x - denom).glibc_exp()).collect();
    df.push("prior", Value::dbl(prior));
    df.push("SNP.PP", Value::dbl(pp));
    Ok(Value::Frame(df))
}
