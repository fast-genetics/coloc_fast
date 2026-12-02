// The bundled answer key (tests/golden, made by validation/golden/make_golden.R with the pinned
// original): every call of every case must give the original's warnings, error or value, with
// every bit of every number.
use coloc_fast::abf::{check_dataset, coloc_abf, finemap_abf, Dataset};
use fast_base::golden::{self, Call, Case};
use fast_base::{Outcome, Value};

fn num(s: &str) -> f64 { s.parse().unwrap_or_else(|_| panic!("number {s}")) }
/// The list coloc was given: the columns named by `cols<k>` of the table, then type, N, s, sdY.
fn dataset(case: &Case, call: &Call, k: usize) -> Dataset {
    let table = case.frame(&format!("d{k}.tsv"));
    let mut d = Dataset::default();
    for c in call.arg(&format!("cols{k}")).unwrap_or("").split(',').filter(|c| !c.is_empty()) {
        d.set(c, table.get(c).unwrap_or_else(|| panic!("column {c}")).clone());
    }
    if let Some(t) = call.arg(&format!("type{k}")) { d.set("type", Value::str(vec![t])); }
    for e in ["N", "s", "sdY"] { if let Some(v) = call.arg(&format!("{e}{k}")) { d.set(e, Value::dbl(vec![num(v)])); } }
    d
}
fn outcome(warnings: Vec<String>, value: Result<Value, String>) -> Outcome { Outcome { warnings, value } }

fn port(case: &Case, call: &Call) -> Option<Outcome> {
    let p = |n: &str, default: f64| call.arg(n).map(num).unwrap_or(default);
    let mut w = Vec::new();
    match call.function.as_str() {
        "coloc.abf" => {
            let (d1, d2) = (dataset(case, call, 1), dataset(case, call, 2));
            let maf = call.arg("common_maf").map(|_| case.frame("d1.tsv").get("MAF").unwrap().clone());
            let v = coloc_abf(&d1, &d2, maf.as_ref(), p("p1", 1e-4), p("p2", 1e-4), p("p12", 1e-5), &mut w);
            Some(outcome(w, v))
        }
        "finemap.abf" => { let v = finemap_abf(&dataset(case, call, 1), p("p1", 1e-4), &mut w); Some(outcome(w, v)) }
        "check_dataset" => { let v = check_dataset(&dataset(case, call, 1), "1", &mut w).map(|_| Value::Null); Some(outcome(w, v)) }
        _ => None,
    }
}

fn report(prefix: &str) {
    let r = golden::run(prefix, &port);
    eprintln!("{prefix}: {} identical, {} different, {} not ported", r.identical, r.different.len(), r.not_ported.len());
    for d in r.different.iter().take(12) { eprintln!("  {d}"); }
    assert!(r.different.is_empty(), "{} calls of {prefix} differ from the original", r.different.len());
}
#[test] fn abf() { report("abf_"); }
#[test] fn errors() { report("err_"); }
#[test] fn finemap() { report("finemap_"); }
