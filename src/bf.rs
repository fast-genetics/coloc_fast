// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! `coloc.bf_bf()` and `finemap.bf()` of coloc 5.2.3 (R/susie.R): colocalisation of every pair
//! of rows of two matrices of log Bayes factors (the credible sets of two SuSiE fits),
//! operation for operation. Priors are single numbers; a prior per variant is not ported
//! (in coloc 5.2.3 it does not give five probabilities, see docs/COLOC_NOTES.md).
use crate::abf::{combine_abf, logsum};
use fast_base::{Frame, Value, NA_REAL};
use fast_libm::Glibc;
use fast_rstats::linalg::Matrix;
use fast_rstats::stats::{row_sums, which_max};

/// A matrix of log Bayes factors: one row per credible set, one named column per variant,
/// and possibly a column "null".
#[derive(Clone, Debug, Default)]
pub struct Bf {
    pub names: Vec<String>,
    pub rows: Vec<Vec<f64>>,
}
impl Bf {
    fn col(&self, name: &str) -> Option<usize> { self.names.iter().position(|n| n == name) }
    /// `bf - matrix(bf[, "null"], nrow, ncol)`, when there is such a column.
    fn minus_null(&self) -> Bf {
        match self.col("null") {
            Some(k) => Bf { names: self.names.clone(), rows: self.rows.iter().map(|r| r.iter().map(|v| v - r[k]).collect()).collect() },
            None => self.clone(),
        }
    }
    fn select(&self, keep: &[usize]) -> Bf {
        Bf { names: keep.iter().map(|&k| self.names[k].clone()).collect(), rows: self.rows.iter().map(|r| keep.iter().map(|&k| r[k]).collect()).collect() }
    }
    fn matrix(&self) -> Matrix {
        let (nr, nc) = (self.rows.len(), self.names.len());
        let mut data = vec![0.0; nr * nc];
        for (i, r) in self.rows.iter().enumerate() { for (j, v) in r.iter().enumerate() { data[j * nr + i] = *v; } }
        Matrix::new(nr, nc, data)
    }
}

/// `logbf_to_pp(bf, pi, last_is_null = TRUE)` for one number `pi`: the posterior of each
/// column, the last column taken as the null whatever its name (as the original does).
fn logbf_to_pp(bf: &Bf, pi: f64) -> Bf {
    let nc = bf.names.len();
    let n = nc as f64 - 1.0;
    let pi = if pi > 1.0 / n { 1.0 / n } else { pi };
    let mut prior = vec![pi; nc.saturating_sub(1)];
    prior.push(1.0 - n * pi);
    if prior.iter().any(|&p| p == 0.0) {
        for p in prior.iter_mut() { if *p == 0.0 { *p = 1e-16; } }
        let s = fast_rstats::stats::sum(&prior, false);
        for p in prior.iter_mut() { *p /= s; }
    }
    let lp: Vec<f64> = prior.iter().map(|p| p.glibc_ln()).collect();
    let rows = bf.rows.iter().map(|r| {
        let last = r[nc - 1];
        let x: Vec<f64> = r.iter().zip(&lp).map(|(v, l)| (v - last) + l).collect();
        let denom = logsum(&x);
        x.iter().map(|v| (v - denom).glibc_exp()).collect()
    }).collect();
    Bf { names: bf.names.clone(), rows }
}
/// P(H0) of each row and the share of the posterior that lies on the variants of `isnps`.
fn null_and_share(pp: &Bf, isnps: &[String]) -> (Vec<f64>, Vec<f64>) {
    let not_null: Vec<usize> = (0..pp.names.len()).filter(|&k| pp.names[k] != "null").collect();
    let ph0 = match pp.col("null") {
        Some(k) => pp.rows.iter().map(|r| r[k]).collect(),
        None => row_sums(&pp.matrix(), false).iter().map(|s| 1.0 - s).collect(),
    };
    let shared: Vec<usize> = isnps.iter().map(|s| pp.col(s).unwrap()).collect();
    let (a, b) = (row_sums(&pp.select(&shared).matrix(), false), row_sums(&pp.select(&not_null).matrix(), false));
    (ph0, a.iter().zip(&b).map(|(x, y)| x / y).collect())
}
fn first_max_name(names: &[String], row: &[f64]) -> Option<String> { which_max(row).map(|k| names[k].clone()) }
fn ints(v: impl Iterator<Item = usize>) -> Value { Value::int(v.map(|x| x as i32).collect()) }
fn no_snps() -> Value { let mut f = Frame::new(); f.push("nsnps", Value::Lgl(vec![None], None)); Value::Frame(f) }

/// `coloc.bf_bf(bf1, bf2, p1, p2, p12, overlap.min, trim_by_posterior)`.
#[allow(clippy::too_many_arguments)]
pub fn coloc_bf_bf(bf1: &Bf, bf2: &Bf, p1: f64, p2: f64, p12: f64, overlap_min: f64, trim: bool, w: &mut Vec<String>) -> Result<Value, String> {
    // expand.grid(i, j): i runs fastest
    let mut todo: Vec<(usize, usize)> = (0..bf2.rows.len()).flat_map(|j| (0..bf1.rows.len()).map(move |i| (i, j))).collect();
    let mut isnps: Vec<String> = Vec::new();
    for n in &bf1.names { if n != "null" && bf2.names.contains(n) && !isnps.contains(n) { isnps.push(n.clone()); } }
    if isnps.is_empty() { return Ok(no_snps()); }
    let (bf1, bf2) = (bf1.minus_null(), bf2.minus_null());
    let (pp1, pp2) = (logbf_to_pp(&bf1, p1), logbf_to_pp(&bf2, p2));
    let (ph0_1, prop1) = null_and_share(&pp1, &isnps);
    let (ph0_2, prop2) = null_and_share(&pp2, &isnps);
    if trim {
        let drop: Vec<bool> = todo.iter().map(|&(i, j)| prop1[i] < overlap_min || prop2[j] < overlap_min).collect();
        if drop.iter().all(|&d| d) {
            w.push("snp overlap too small between datasets: too few snps with high posterior in one trait represented in other".into());
            let hit = |pp: &Bf, k: usize| first_max_name(&pp.names, &pp.rows[k]);
            let mut s = Frame::new();
            s.push("nsnps", Value::int(vec![isnps.len() as i32; todo.len()]));
            s.push("hit1", Value::Str(todo.iter().map(|&(i, _)| hit(&pp1, i)).collect(), None));
            s.push("hit2", Value::Str(todo.iter().map(|&(_, j)| hit(&pp2, j)).collect(), None));
            s.push("PP.H0.abf", Value::dbl(todo.iter().map(|&(i, j)| if ph0_2[j] < ph0_1[i] { ph0_2[j] } else { ph0_1[i] }).collect()));
            for h in 1..5 { s.push(format!("PP.H{h}.abf"), Value::Lgl(vec![None; todo.len()], None)); }
            s.push("idx1", ints(todo.iter().map(|t| t.0 + 1)));
            s.push("idx2", ints(todo.iter().map(|t| t.1 + 1)));
            return Ok(Value::List(vec![("summary".into(), Value::Frame(s))]));
        }
        todo = todo.into_iter().zip(drop).filter(|(_, d)| !d).map(|(t, _)| t).collect();
    }
    let sel = |b: &Bf| if isnps.len() != b.names.len() { b.select(&isnps.iter().map(|s| b.col(s).unwrap()).collect::<Vec<_>>()) } else { b.clone() };
    let (bf1, bf2) = (sel(&bf1), sel(&bf2));
    let n = isnps.len();
    let mut summary: Vec<(Option<String>, Option<String>, [f64; 5])> = Vec::with_capacity(todo.len());
    let mut pp_cols: Vec<Vec<f64>> = Vec::with_capacity(todo.len());
    for &(i, j) in &todo {
        let (b1, b2) = (&bf1.rows[i], &bf2.rows[j]);
        let lsum: Vec<f64> = b1.iter().zip(b2).map(|(a, b)| a + b).collect();
        let denom = logsum(&lsum);
        let mut snp_pp: Vec<f64> = lsum.iter().map(|l| (l - denom).glibc_exp()).collect();
        let mut pp = combine_abf(b1, b2, p1, p2, p12);
        pp_cols.push(snp_pp.clone());
        if snp_pp.iter().all(|v| v.is_nan()) { snp_pp.iter_mut().for_each(|v| *v = 0.0); pp = [1.0, 0.0, 0.0, 0.0, 0.0]; }
        let hit1 = first_max_name(&bf1.names, b1);
        if hit1.is_none() { pp[0] = 0.0; pp[2] = 1.0; }
        let hit2 = first_max_name(&bf2.names, b2);
        if hit2.is_none() { pp[0] = 0.0; pp[1] = 1.0; }
        summary.push((Some(hit1.unwrap_or_else(|| "-".into())), Some(hit2.unwrap_or_else(|| "-".into())), pp));
    }
    let mut s = Frame::new();
    s.push("nsnps", Value::int(vec![n as i32; todo.len()]));
    s.push("hit1", Value::Str(summary.iter().map(|r| r.0.clone()).collect(), None));
    s.push("hit2", Value::Str(summary.iter().map(|r| r.1.clone()).collect(), None));
    for h in 0..5 { s.push(format!("PP.H{h}.abf"), Value::dbl(summary.iter().map(|r| r.2[h]).collect())); }
    s.push("idx1", ints(todo.iter().map(|t| t.0 + 1)));
    s.push("idx2", ints(todo.iter().map(|t| t.1 + 1)));
    let mut r = Frame::new();
    r.push("snp", Value::str(isnps.clone()));
    for (k, c) in pp_cols.into_iter().enumerate() {
        r.push(if todo.len() > 1 { format!("SNP.PP.H4.row{}", k + 1) } else { "SNP.PP.H4.abf".to_string() }, Value::dbl(c));
    }
    Ok(Value::List(vec![("summary".into(), Value::Frame(s)), ("results".into(), Value::Frame(r)), ("priors".into(), Value::dbl(vec![p1, p2, p12]))]))
}

/// `finemap.bf(bf1, p1)`: the posterior of each variant within each row.
pub fn finemap_bf(bf1: &Bf, p1: f64) -> Result<Value, String> {
    let isnps: Vec<String> = bf1.names.iter().filter(|n| *n != "null").cloned().collect();
    if isnps.is_empty() { return Ok(no_snps()); }
    let bf = bf1.minus_null();
    let bf = bf.select(&isnps.iter().map(|s| bf.col(s).unwrap()).collect::<Vec<_>>());
    let nrow = bf.rows.len();
    let mut hits = Vec::with_capacity(nrow);
    let mut r = Frame::new();
    r.push("snp", Value::str(isnps.clone()));
    for (k, row) in bf.rows.iter().enumerate() {
        let denom = logsum(row);
        let pp: Vec<f64> = row.iter().map(|v| (v - denom).glibc_exp()).collect();
        if pp.iter().all(|v| v.is_nan()) { return Err("object 'pp.abf' not found".into()); }
        hits.push(Some(first_max_name(&bf.names, row).unwrap_or_else(|| "-".into())));
        r.push(if nrow > 1 { format!("SNP.PP.row{}", k + 1) } else { "SNP.PP.abf".to_string() }, Value::dbl(pp));
    }
    let _ = NA_REAL;
    let mut s = Frame::new();
    s.push("nsnps", Value::int(vec![isnps.len() as i32; nrow]));
    s.push("hit", Value::Str(hits, None));
    Ok(Value::List(vec![("summary".into(), Value::Frame(s)), ("results".into(), Value::Frame(r)), ("priors".into(), Value::dbl(vec![p1]))]))
}
