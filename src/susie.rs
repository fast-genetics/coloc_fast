// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! `coloc.susie()` and `runsusie()` of coloc 5.2.3 (R/susie.R): a SuSiE fit of each trait, then
//! the colocalisation of every pair of their credible sets (`coloc.bf_bf`). The fits are
//! `susie_rss()` of susieR, and they are made by the susie_fast program, which reproduces it:
//! coloc_fast starts it once per fit and hands R's random-number state from one fit to the
//! next, as one R session would.
use crate::abf::{check_dataset_req, Dataset};
use crate::bf::{coloc_bf_bf, Bf};
use fast_base::{Frame, Value};
use std::path::PathBuf;
use std::process::Command;

/// How the fits are run: the susie_fast program, a directory for its files, the seed set
/// before the first fit (`set.seed`), and options added to every fit (what `susie.args` is in R).
pub struct Runner {
    pub program: String,
    pub dir: PathBuf,
    pub seed: u32,
    pub extra: Vec<String>,
    /// `maxit`: the iterations of the first fit (100)
    pub max_iter: usize,
    /// `repeat_until_convergence` (true)
    pub repeat: bool,
    calls: usize,
}
/// What is needed of one fit.
pub struct Fit {
    pub converged: bool,
    /// the single effect (from 1) of each credible set, in the order of the sets
    pub cs_index: Vec<usize>,
    /// the log Bayes factors of every single effect, one row each
    pub lbf_variable: Vec<Vec<f64>>,
}
fn f64s(path: &std::path::Path) -> Result<Vec<f64>, String> {
    let raw = std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    Ok(raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}
fn write_f64s(path: &std::path::Path, v: &[f64]) -> Result<(), String> {
    let mut raw = Vec::with_capacity(8 * v.len());
    for x in v { raw.extend_from_slice(&x.to_le_bytes()); }
    std::fs::write(path, raw).map_err(|e| format!("cannot write {}: {e}", path.display()))
}
impl Runner {
    pub fn new(program: &str, seed: u32, extra: Vec<String>) -> Result<Runner, String> {
        let dir = std::env::temp_dir().join(format!("coloc_fast_susie_{}_{:x}", std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.subsec_nanos()).unwrap_or(0)));
        std::fs::create_dir_all(&dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
        Ok(Runner { program: program.to_string(), dir, seed, extra, max_iter: 100, repeat: true, calls: 0 })
    }
    /// `susie_rss(z = z, R = ld, n = n, max_iter = max_iter)` by susie_fast, in its exact mode.
    pub fn fit(&mut self, z: &[f64], ld: &[f64], n: f64, max_iter: usize) -> Result<Fit, String> {
        let p = |name: &str| self.dir.join(name);
        write_f64s(&p("z.f64"), z)?;
        write_f64s(&p("ld.f64"), ld)?;
        let out = p("fit");
        let _ = std::fs::remove_dir_all(&out);
        let mut cmd = Command::new(&self.program);
        cmd.arg("fit").arg("--exact").arg("--z-bin").arg(p("z.f64")).arg("--ld").arg(p("ld.f64")).args(["--ld-format", "f64", "--threads", "1"])
            .arg("--n").arg(format!("{n}")).arg("--max-iter").arg(max_iter.to_string()).arg("--out-bin").arg(&out).arg("--rng-state-out").arg(p("rng.state"));
        if self.calls == 0 { cmd.arg("--seed").arg(self.seed.to_string()); } else { cmd.arg("--rng-state-in").arg(p("rng.state")); }
        cmd.args(&self.extra);
        self.calls += 1;
        let o = cmd.output().map_err(|e| format!("cannot run the susie_fast program '{}' ({e}): it makes the SuSiE fits; put it on the PATH or name it with --susie-fast", self.program))?;
        let err = String::from_utf8_lossy(&o.stderr);
        match o.status.code() {
            Some(0) => {}
            // susieR itself stops on this input: its message
            Some(3) => return Err(std::fs::read_to_string(out.join("error.txt")).map(|s| s.trim_end().to_string()).unwrap_or_else(|_| err.trim_end().to_string())),
            _ => return Err(format!("susie_fast failed: {}", err.trim_end())),
        }
        let meta = f64s(&out.join("meta.f64"))?;
        let (l, pv) = (meta[0] as usize, meta[1] as usize);
        let lbf = f64s(&out.join("lbf_variable.f64"))?;
        let sets = f64s(&out.join("sets.f64"))?;
        let mut cs_index = Vec::new();
        let mut i = 0;
        while i + 6 <= sets.len() { cs_index.push(sets[i] as usize); i += 6 + sets[i + 1] as usize; }
        Ok(Fit { converged: meta[3] != 0.0, cs_index, lbf_variable: (0..l).map(|k| lbf[k * pv..(k + 1) * pv].to_vec()).collect() })
    }
}
impl Drop for Runner {
    fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.dir); }
}

/// `runsusie(d, suffix)`: the checks, z from the effects, the LD matrix in the order of the
/// variants, and `susie_rss` with 100 iterations, again with a hundred times as many until it
/// has converged. Returns the fit and the names of the variants.
pub fn runsusie(d: &Dataset, suffix: &str, run: &mut Runner, w: &mut Vec<String>) -> Result<(Fit, Vec<String>), String> {
    check_dataset_req(d, suffix, &["beta", "varbeta", "LD", "snp", "N"], w)?;
    let ld = d.ld.as_ref().ok_or("LD required")?;
    let snp: Vec<String> = match d.get("snp") { Some(Value::Str(v, _)) => v.iter().map(|s| s.clone().unwrap_or_default()).collect(), _ => return Err("snp must be names".into()) };
    let (b, v) = (d.num("beta").unwrap_or_default(), d.num("varbeta").unwrap_or_default());
    let z: Vec<f64> = b.iter().zip(&v).map(|(&b, &v)| b / v.sqrt()).collect();
    let at: std::collections::HashMap<&str, usize> = ld.names.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let k = ld.names.len();
    let idx: Vec<usize> = snp.iter().map(|s| at[s.as_str()]).collect();
    let mut r = Vec::with_capacity(idx.len() * idx.len());
    for &i in &idx { for &j in &idx { r.push(ld.m[i * k + j]); } }
    let n = d.num("N").and_then(|x| x.first().copied()).unwrap_or(f64::NAN);
    let mut max_iter = run.max_iter;
    loop {
        let fit = run.fit(&z, &r, n, max_iter)?;
        if fit.converged { return Ok((fit, snp)); }
        // susieR's warning, which the caller of coloc.susie sees
        w.push(format!("IBSS algorithm did not converge in {max_iter} iterations!\n                  Please check consistency between summary statistics and LD matrix.\n                  See https://stephenslab.github.io/susieR/articles/susierss_diagnostic.html"));
        if !run.repeat { return Err(format!("susie_rss() did not converge in {max_iter} iterations. Try running with run_until_convergence=TRUE")); }
        max_iter = max_iter.saturating_mul(100);
    }
}

/// `coloc.susie(dataset1, dataset2, p1, p2, p12, overlap.min, trim_by_posterior)`.
#[allow(clippy::too_many_arguments)]
pub fn coloc_susie(d1: &Dataset, d2: &Dataset, p1: f64, p2: f64, p12: f64, overlap_min: f64, trim: bool, run: &mut Runner, w: &mut Vec<String>) -> Result<Value, String> {
    let (s1, snp1) = runsusie(d1, "1", run, w)?;
    let (s2, snp2) = runsusie(d2, "2", run, w)?;
    if s1.cs_index.is_empty() || s2.cs_index.is_empty() {
        let mut f = Frame::new();
        f.push("nsnps", Value::Lgl(vec![None], None));
        return Ok(Value::Frame(f));
    }
    let bf = |s: &Fit, names: Vec<String>| Bf { names, rows: s.cs_index.iter().map(|&l| s.lbf_variable[l - 1].clone()).collect() };
    let ret = coloc_bf_bf(&bf(&s1, snp1), &bf(&s2, snp2), p1, p2, p12, overlap_min, trim, w)?;
    // the rows of the two matrices become the single effects they came from
    let Value::List(mut items) = ret else { return Err("incorrect number of dimensions".into()) };
    for (name, v) in items.iter_mut() {
        if name != "summary" { continue; }
        if let Value::Frame(f) = v {
            for (col, cs) in [("idx1", &s1.cs_index), ("idx2", &s2.cs_index)] {
                if let Some((_, Value::Int(x, _))) = f.cols.iter_mut().find(|(n, _)| n == col) {
                    for e in x.iter_mut() { *e = e.map(|i| cs[i as usize - 1] as i32); }
                }
            }
        }
    }
    Ok(Value::List(items))
}
