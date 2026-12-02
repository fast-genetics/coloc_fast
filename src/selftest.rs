// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! `coloc_fast selftest`: a few cases of the bundled answer key, compiled into the program,
//! run on this machine and compared with what the original returned, bit for bit; and the
//! order of names against R's own.
use crate::abf::{coloc_abf, finemap_abf, Dataset};
use crate::bf::{coloc_bf_bf, finemap_bf, Bf};
use fast_base::{Outcome, Table, Value};
use std::collections::HashSet;

macro_rules! key { ($($p:literal),*) => { &[$(($p, include_str!(concat!("../tests/golden/", $p)))),*] } }
const FILES: &[(&str, &str)] = key!(
    "abf_shared_rs/d1.tsv", "abf_shared_rs/d2.tsv", "abf_shared_rs/expected/input.d1.tsv.txt", "abf_shared_rs/expected/input.d2.tsv.txt",
    "abf_shared_rs/expected/sdy.txt", "abf_shared_rs/expected/est.txt", "abf_shared_rs/expected/pval_cc.txt", "abf_shared_rs/expected/quant_cc.txt",
    "err_dup_snp/d1.tsv", "err_dup_snp/d2.tsv", "err_dup_snp/expected/input.d1.tsv.txt", "err_dup_snp/expected/input.d2.tsv.txt", "err_dup_snp/expected/sdy.txt",
    "finemap_shared/d1.tsv", "finemap_shared/expected/input.d1.tsv.txt", "finemap_shared/expected/est.txt",
    "bf_same_snps/bf1.tsv", "bf_same_snps/bf2.tsv", "bf_same_snps/expected/default.txt", "bf_same_snps/expected/fm.txt",
    "sens_shared/d1.tsv", "sens_shared/d2.tsv", "sens_shared/expected/input.d1.tsv.txt", "sens_shared/expected/input.d2.tsv.txt", "sens_shared/expected/h4.txt",
    "collate/names.txt", "collate/sorted.txt");
fn file(name: &str) -> &'static str { FILES.iter().find(|(n, _)| *n == name).map(|(_, t)| *t).unwrap_or("") }

fn dataset(case: &str, k: usize, cols: &str, ty: &str, extra: &[(&str, f64)]) -> Dataset {
    let doubles: HashSet<String> = file(&format!("{case}/expected/input.d{k}.tsv.txt")).lines().filter_map(|l| l.strip_prefix("input$")).filter_map(|l| l.split(' ').next()).map(|s| s.to_string()).collect();
    let frame = Table::parse(file(&format!("{case}/d{k}.tsv"))).unwrap_or_default().typed(&doubles);
    let mut d = Dataset::default();
    for c in cols.split(',') { if let Some(v) = frame.get(c) { d.set(c, v.clone()); } }
    d.set("type", Value::str(vec![ty]));
    for (n, v) in extra { d.set(n, Value::dbl(vec![*v])); }
    d
}
fn bf(name: &str) -> Bf {
    let t = Table::parse(file(name)).unwrap_or_default();
    Bf { names: t.names.clone(), rows: (0..t.nrow()).map(|i| t.cols.iter().map(|c| fast_base::table::parse_f64(&c[i]).unwrap_or(f64::NAN)).collect()).collect() }
}
fn same(case: &str, call: &str, w: Vec<String>, v: Result<Value, String>) -> bool {
    let got = Outcome { warnings: w, value: v }.lines(call);
    let want: Vec<&str> = file(&format!("{case}/expected/{call}.txt")).lines().collect();
    let ok = got.iter().map(|s| s.as_str()).eq(want.iter().copied()) && !want.is_empty();
    if !ok { println!("bundled case {case}/{call}: MISMATCH"); }
    ok
}

pub fn run() -> i32 {
    const BV: &str = "snp,position,beta,varbeta";
    const BVM: &str = "snp,position,beta,varbeta,MAF";
    const PV: &str = "snp,position,pvalues,MAF";
    let mut ok = true;
    let mut n = 0;
    let mut abf = |case: &str, call: &str, d1: Dataset, d2: Dataset| { let mut w = Vec::new(); let v = coloc_abf(&d1, &d2, None, 1e-4, 1e-4, 1e-5, &mut w); n += 1; ok &= same(case, call, w, v); };
    abf("abf_shared_rs", "sdy", dataset("abf_shared_rs", 1, BV, "quant", &[("sdY", 1.0)]), dataset("abf_shared_rs", 2, BV, "quant", &[("sdY", 1.0)]));
    abf("abf_shared_rs", "est", dataset("abf_shared_rs", 1, BVM, "quant", &[("N", 5000.0)]), dataset("abf_shared_rs", 2, BVM, "quant", &[("N", 20000.0)]));
    abf("abf_shared_rs", "pval_cc", dataset("abf_shared_rs", 1, PV, "cc", &[("N", 5000.0), ("s", 0.3)]), dataset("abf_shared_rs", 2, PV, "cc", &[("N", 20000.0), ("s", 0.2)]));
    abf("abf_shared_rs", "quant_cc", dataset("abf_shared_rs", 1, BV, "quant", &[("sdY", 1.0)]), dataset("abf_shared_rs", 2, BV, "cc", &[]));
    abf("err_dup_snp", "sdy", dataset("err_dup_snp", 1, BV, "quant", &[("sdY", 1.0)]), dataset("err_dup_snp", 2, BV, "quant", &[("sdY", 1.0)]));
    { let mut w = Vec::new(); let v = finemap_abf(&dataset("finemap_shared", 1, BVM, "quant", &[("N", 5000.0)]), 1e-4, &mut w); n += 1; ok &= same("finemap_shared", "est", w, v); }
    { let mut w = Vec::new(); let v = coloc_bf_bf(&bf("bf_same_snps/bf1.tsv"), &bf("bf_same_snps/bf2.tsv"), 1e-4, 1e-4, 5e-6, 0.5, true, &mut w); n += 1; ok &= same("bf_same_snps", "default", w, v); }
    { let v = finemap_bf(&bf("bf_same_snps/bf1.tsv"), 1e-4); n += 1; ok &= same("bf_same_snps", "fm", Vec::new(), v); }
    {
        let mut w = Vec::new();
        let v = coloc_abf(&dataset("sens_shared", 1, BV, "quant", &[("sdY", 1.0)]), &dataset("sens_shared", 2, BV, "quant", &[("sdY", 1.0)]), None, 1e-4, 1e-4, 1e-5, &mut w);
        let s = match &v { Ok(Value::List(o)) => o.iter().filter_map(|(k, v)| match v { Value::Dbl(x, _) => Some((k.clone(), x.clone())), _ => None }).collect::<Vec<_>>(), _ => Vec::new() };
        let get = |n: &str| s.iter().find(|(k, _)| k == n).map(|(_, v)| v.clone()).unwrap_or_default();
        n += 1;
        ok &= !s.is_empty() && same("sens_shared", "h4", Vec::new(), crate::sens::sensitivity(&get("summary"), &get("priors"), "H4 > 0.5", 100, true));
    }
    println!("bundled cases against coloc 5.2.3 in R 4.3.3 ({n} calls, every number bit for bit): {}", if ok { "ok" } else { "MISMATCH" });
    let mut names: Vec<&str> = file("collate/names.txt").lines().collect();
    names.sort_by(|a, b| fast_rstats::text::collate(a, b));
    let ok_names = names.iter().copied().eq(file("collate/sorted.txt").lines());
    println!("the order of {} names against R's: {}", names.len(), if ok_names { "ok" } else { "MISMATCH" });
    if ok && ok_names { 0 } else { 1 }
}
