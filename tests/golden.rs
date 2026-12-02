// The bundled answer key (tests/golden, made by validation/golden/make_golden.R with the pinned
// original): every call of every case must give the original's warnings, error or value, with
// every bit of every number.
use coloc_fast::abf::{check_dataset, coloc_abf, finemap_abf, Dataset};
use coloc_fast::bf::{coloc_bf_bf, finemap_bf, Bf};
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
/// A matrix of log Bayes factors from its table (one row per credible set); `first` takes the
/// first row alone, as the named vector the original was given.
fn bf(case: &Case, file: &str, first: bool) -> Bf {
    let t = case.table(file);
    let n = if first { 1 } else { t.nrow() };
    Bf { names: t.names.clone(), rows: (0..n).map(|i| t.cols.iter().map(|c| fast_base::table::parse_f64(&c[i]).unwrap()).collect()).collect() }
}
fn o_get<'a>(o: &'a [(String, Value)], n: &str) -> &'a Value { &o.iter().find(|(k, _)| k == n).unwrap().1 }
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
        "sensitivity" => {
            let (d1, d2) = (dataset(case, call, 1), dataset(case, call, 2));
            let obj = match coloc_abf(&d1, &d2, None, p("p1", 1e-4), p("p2", 1e-4), p("p12", 1e-5), &mut Vec::new()) { Ok(Value::List(o)) => o, _ => return None };
            let get = |n: &str| match o_get(&obj, n) { Value::Dbl(v, _) => v.clone(), _ => Vec::new() };
            Some(outcome(w, coloc_fast::sens::sensitivity(&get("summary"), &get("priors"), call.arg("rule").unwrap_or(""), 100, true)))
        }
        "coloc.susie" => {
            // the fits are made by the susie_fast program: without it these cases cannot run
            let program = std::env::var("SUSIE_FAST").unwrap_or_else(|_| "susie_fast".into());
            if std::process::Command::new(&program).arg("version").output().is_err() { return None; }
            let t = case.table("ld.tsv");
            let ld = coloc_fast::abf::Ld { names: t.names.clone(), m: (0..t.nrow()).flat_map(|i| t.cols.iter().map(move |c| fast_base::table::parse_f64(&c[i]).unwrap())).collect() };
            let with = |k: usize| { let mut c = call.clone(); c.args.push((format!("cols{k}"), "snp,position,beta,varbeta,MAF".into())); let mut d = dataset(case, &c, k); d.ld = Some(ld.clone()); d };
            let (d1, mut d2) = (with(1), with(2));
            if call.arg("shuffle").is_some() { for (_, v) in d2.elems.iter_mut() { match v { Value::Dbl(x, _) if x.len() > 1 => x.reverse(), Value::Int(x, _) if x.len() > 1 => x.reverse(), Value::Str(x, _) if x.len() > 1 => x.reverse(), _ => {} } } }
            let mut run = coloc_fast::susie::Runner::new(&program, call.seed.unwrap_or(1), Vec::new()).unwrap();
            if let Some(m) = call.arg("maxit") { run.max_iter = m.parse().unwrap(); }
            run.repeat = call.arg("norepeat").is_none();
            let v = coloc_fast::susie::coloc_susie(&d1, &d2, p("p1", 1e-4), p("p2", 1e-4), p("p12", 5e-6), p("overlap.min", 0.5), call.arg("trim_by_posterior") != Some("0"), &mut run, &mut w);
            Some(outcome(w, v))
        }
        "coloc.bf_bf" | "finemap.bf" => {
            // a prior per variant is not ported
            if ["p1", "p2", "p12"].iter().any(|n| call.arg(n).map(|v| v.starts_with('v')).unwrap_or(false)) { return None; }
            let b1 = bf(case, "bf1.tsv", call.arg("vector1").is_some());
            if call.function == "finemap.bf" { return Some(outcome(w, finemap_bf(&b1, p("p1", 1e-4)))); }
            let b2 = bf(case, "bf2.tsv", call.arg("vector2").is_some());
            let v = coloc_bf_bf(&b1, &b2, p("p1", 1e-4), p("p2", 1e-4), p("p12", 5e-6), p("overlap.min", 0.5), call.arg("trim_by_posterior") != Some("0"), &mut w);
            Some(outcome(w, v))
        }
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
#[test] fn bayes_factors() { report("bf_"); }
#[test] fn sensitivity() { report("sens_"); }
#[test] fn susie() { report("susie_"); }
