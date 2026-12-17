// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! The commands for one call of a function of coloc on tables in files: `abf`, `finemap`, `bf`,
//! `finemap-bf` and `sensitivity`. A dataset is a tab-separated table with coloc's own names
//! for its columns (snp, position, beta, varbeta, pvalues, MAF, N), and the elements that are
//! single values (type, N, s, sdY) are options.
use crate::abf::{coloc_abf_ordered, finemap_abf, Dataset};
use crate::bf::{coloc_bf_bf, finemap_bf, Bf};
use crate::fread::{parse_exact, parse_fread};
use crate::sens::sensitivity;
use fast_base::{Frame, Value};
use std::io::Write;

pub struct Args(pub Vec<String>);
impl Args {
    pub fn get(&self, n: &str) -> Option<&str> { self.0.iter().position(|x| x == n).and_then(|i| self.0.get(i + 1)).map(|s| s.as_str()) }
    pub fn flag(&self, n: &str) -> bool { self.0.iter().any(|x| x == n) }
    pub fn num(&self, n: &str) -> Result<Option<f64>, String> {
        match self.get(n) { None => Ok(None), Some(v) => v.parse::<f64>().map(Some).map_err(|_| format!("{n}: '{v}' is not a number")) }
    }
    pub fn need(&self, n: &str) -> Result<&str, String> { self.get(n).ok_or_else(|| format!("{n} is required")) }
    /// Every option must be one of `known` (with a value) or of `flags`.
    pub fn check(&self, known: &[&str], flags: &[&str]) -> Result<(), String> {
        let mut i = 1;
        while i < self.0.len() {
            let a = self.0[i].as_str();
            if known.contains(&a) { if i + 1 >= self.0.len() { return Err(format!("{a} needs a value")); } i += 2; }
            else if flags.contains(&a) { i += 1; }
            else { return Err(format!("unknown option '{a}'")); }
        }
        Ok(())
    }
}

const NUMERIC: [&str; 6] = ["beta", "varbeta", "pvalues", "MAF", "N", "position"];
/// A dataset from its table: the columns coloc knows, in the order of the file (which is the
/// order in which the original would report a problem), then type, N, s and sdY from the options.
pub fn read_dataset(path: &str, a: &Args, k: &str, exact: bool) -> Result<Dataset, String> {
    let parse: fn(&str) -> f64 = if exact { parse_fread } else { parse_exact };
    let t = fast_base::Table::read(std::path::Path::new(path))?;
    let mut d = Dataset::default();
    for (name, col) in t.names.iter().zip(&t.cols) {
        if !(NUMERIC.contains(&name.as_str()) || name == "snp") { continue; }
        let na = |s: &String| s == "NA" || s.is_empty();
        let v = if name == "snp" { Value::Str(col.iter().map(|s| if s == "NA" { None } else { Some(s.clone()) }).collect(), None) }
            else if exact && name == "pvalues" {
                let numbers: Option<Vec<_>> = col.iter().map(|s| if na(s) { Some(fast_base::NA_REAL) } else { crate::fread::parse_fread_field(s) }).collect();
                match numbers {
                    Some(x) => Value::dbl(x),
                    None => Value::Str(col.iter().map(|s| if na(s) { None } else { Some(s.clone()) }).collect(), None),
                }
            }
            else if (name == "position" || name == "N") && col.iter().all(|s| na(s) || s.parse::<i32>().is_ok()) { Value::Int(col.iter().map(|s| s.parse::<i32>().ok()).collect(), None) }
            else { Value::dbl(col.iter().map(|s| if na(s) { fast_base::NA_REAL } else { parse(s) }).collect()) };
        d.set(name, v);
    }
    if let Some(t) = a.get(&format!("--type{k}")) { d.set("type", Value::str(vec![t])); }
    for (opt, name) in [("--n", "N"), ("--s", "s"), ("--sdy", "sdY")] {
        if let Some(v) = a.num(&format!("{opt}{k}"))? { if d.has(name) { return Err(format!("{name} is given both as a column of {path} and as {opt}{k}")); } d.set(name, Value::dbl(vec![v])); }
    }
    Ok(d)
}
/// A matrix of log Bayes factors from its table: the header names the variants (and "null"), each row is a credible set.
pub fn read_bf(path: &str) -> Result<Bf, String> {
    read_bf_mode(path, false)
}
fn read_bf_mode(path: &str, exact: bool) -> Result<Bf, String> {
    let parse: fn(&str) -> f64 = if exact { parse_fread } else { parse_exact };
    let t = fast_base::Table::read(std::path::Path::new(path))?;
    let rows = (0..t.nrow()).map(|i| t.cols.iter().map(|c| parse(&c[i])).collect()).collect();
    Ok(Bf { names: t.names.clone(), rows })
}
fn cell(v: &Value, i: usize) -> String {
    match v {
        Value::Dbl(x, _) => { let y = x[i]; if fast_base::is_na(y) { "NA".into() } else if y.is_nan() { "NaN".into() } else if y.is_infinite() { if y > 0.0 { "Inf".into() } else { "-Inf".into() } } else if y != 0.0 && (y.abs() < 1e-4 || y.abs() >= 1e16) { format!("{y:e}") } else { format!("{y}") } }
        Value::Int(x, _) => x[i].map(|k| k.to_string()).unwrap_or_else(|| "NA".into()),
        Value::Lgl(x, _) => match x[i] { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() },
        Value::Str(x, _) => x[i].clone().unwrap_or_else(|| "NA".into()),
        _ => String::new(),
    }
}
/// A data frame as a tab-separated file; every number is written so that reading it gives the same double.
pub fn write_frame(f: &Frame, path: &str) -> Result<(), String> {
    let mut o: Box<dyn Write> = if path == "-" { Box::new(std::io::stdout().lock()) } else { Box::new(std::io::BufWriter::new(std::fs::File::create(path).map_err(|e| format!("cannot write {path}: {e}"))?)) };
    let e = |e: std::io::Error| e.to_string();
    writeln!(o, "{}", f.cols.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join("\t")).map_err(e)?;
    for i in 0..f.nrow() { writeln!(o, "{}", f.cols.iter().map(|(_, v)| cell(v, i)).collect::<Vec<_>>().join("\t")).map_err(e)?; }
    o.flush().map_err(e)
}
fn list_get<'a>(v: &'a Value, n: &str) -> Option<&'a Value> { match v { Value::List(items) => items.iter().find(|(k, _)| k == n).map(|(_, v)| v), _ => None } }
fn doubles(v: Option<&Value>) -> Vec<f64> { match v { Some(Value::Dbl(x, _)) => x.clone(), _ => Vec::new() } }
/// Warnings to standard error as R shows them; then the value, or the error with exit status 1.
fn finish(w: Vec<String>, v: Result<Value, String>, out: Option<&str>, kind: &str) -> i32 {
    for m in &w { eprintln!("Warning: {m}"); }
    let prefix = out.unwrap_or("-");
    let file = |part: &str| if prefix == "-" { "-".to_string() } else { format!("{prefix}.{part}.tsv") };
    // Files of an earlier run under this prefix never stay next to the output of this one: what this
    // run does not write is removed (a summary without per-variant table), and a run that stops
    // removes every file it would have written.
    let drop = |parts: &[&str]| { if prefix != "-" { for p in parts { let _ = std::fs::remove_file(if p.is_empty() { format!("{prefix}.tsv") } else { format!("{prefix}.{p}.tsv") }); } } };
    let all: &[&str] = match kind { "abf" | "bf" | "finemap-bf" => &["summary", "results"], _ => &[""] };
    let v = match v { Ok(v) => v, Err(e) => { drop(all); eprintln!("Error: {e}"); return 1; } };
    if matches!(kind, "bf" | "finemap-bf") && !matches!(list_get(&v, "results"), Some(Value::Frame(_))) { drop(&["results"]); }
    let res = (|| -> Result<(), String> {
        match kind {
            "abf" => {
                let (s, p) = (doubles(list_get(&v, "summary")), doubles(list_get(&v, "priors")));
                let mut f = Frame::new();
                f.push("nsnps", Value::int(vec![s[0] as i32]));
                for h in 0..5 { f.push(format!("PP.H{h}.abf"), Value::dbl(vec![s[h + 1]])); }
                for (n, x) in ["p1", "p2", "p12"].iter().zip(&p) { f.push(*n, Value::dbl(vec![*x])); }
                write_frame(&f, &file("summary"))?;
                if prefix != "-" { if let Some(Value::Frame(r)) = list_get(&v, "results") { write_frame(r, &file("results"))?; } }
            }
            "bf" | "finemap-bf" => {
                match &v {
                    Value::Frame(f) => write_frame(f, &file("summary"))?,          // no variant in common
                    _ => {
                        if let Some(Value::Frame(s)) = list_get(&v, "summary") { write_frame(s, &file("summary"))?; }
                        if prefix != "-" { if let Some(Value::Frame(r)) = list_get(&v, "results") { write_frame(r, &file("results"))?; } }
                    }
                }
            }
            _ => if let Value::Frame(f) = &v { write_frame(f, &if prefix == "-" { "-".to_string() } else { format!("{prefix}.tsv") })?; },
        }
        Ok(())
    })();
    match res { Ok(()) => 0, Err(e) => { eprintln!("coloc_fast: {e}"); 2 } }
}

pub fn run(cmd: &str, a: &Args) -> Result<i32, String> {
    let exact = a.flag("--exact");
    let p = |n: &str, d: f64| -> Result<f64, String> { Ok(a.num(n)?.unwrap_or(d)) };
    let mut w = Vec::new();
    match cmd {
        "abf" => {
            a.check(&["--d1", "--d2", "--type1", "--type2", "--n1", "--n2", "--s1", "--s2", "--sdy1", "--sdy2", "--p1", "--p2", "--p12", "--out"], &["--exact"])?;
            let (d1, d2) = (read_dataset(a.need("--d1")?, a, "1", exact)?, read_dataset(a.need("--d2")?, a, "2", exact)?);
            let v = coloc_abf_ordered(&d1, &d2, None, p("--p1", 1e-4)?, p("--p2", 1e-4)?, p("--p12", 1e-5)?, exact, &mut w);
            Ok(finish(w, v, a.get("--out"), "abf"))
        }
        "finemap" => {
            a.check(&["--d", "--type", "--n", "--s", "--sdy", "--p1", "--out"], &["--exact"])?;
            let d = read_dataset(a.need("--d")?, a, "", exact)?;
            let v = finemap_abf(&d, p("--p1", 1e-4)?, &mut w);
            Ok(finish(w, v, a.get("--out"), "finemap"))
        }
        "bf" => {
            a.check(&["--bf1", "--bf2", "--p1", "--p2", "--p12", "--overlap-min", "--out"], &["--exact", "--no-trim"])?;
            let v = coloc_bf_bf(&read_bf_mode(a.need("--bf1")?, exact)?, &read_bf_mode(a.need("--bf2")?, exact)?, p("--p1", 1e-4)?, p("--p2", 1e-4)?, p("--p12", 5e-6)?, p("--overlap-min", 0.5)?, !a.flag("--no-trim"), &mut w);
            Ok(finish(w, v, a.get("--out"), "bf"))
        }
        "susie" => {
            a.check(&["--d1", "--d2", "--ld", "--ld2", "--type1", "--type2", "--n1", "--n2", "--s1", "--s2", "--sdy1", "--sdy2", "--p1", "--p2", "--p12", "--overlap-min", "--seed", "--susie-fast", "--susie-args", "--max-iter", "--out"], &["--exact", "--no-trim", "--no-repeat"])?;
            let parse: fn(&str) -> f64 = if exact { parse_fread } else { parse_exact };
            let ld = |path: &str| -> Result<crate::abf::Ld, String> {
                let t = fast_base::Table::read(std::path::Path::new(path))?;
                if t.nrow() != t.names.len() { return Err(format!("{path}: an LD matrix needs as many rows as it has columns (the header names the variants)")); }
                Ok(crate::abf::Ld { names: t.names.clone(), m: (0..t.nrow()).flat_map(|i| t.cols.iter().map(move |c| parse(&c[i]))).collect() })
            };
            let (mut d1, mut d2) = (read_dataset(a.need("--d1")?, a, "1", exact)?, read_dataset(a.need("--d2")?, a, "2", exact)?);
            d1.ld = Some(ld(a.need("--ld")?)?);
            d2.ld = Some(match a.get("--ld2") { Some(f) => ld(f)?, None => d1.ld.clone().unwrap() });
            let extra: Vec<String> = a.get("--susie-args").map(|s| s.split_whitespace().map(|x| x.to_string()).collect()).unwrap_or_default();
            let mut run = crate::susie::Runner::new(a.get("--susie-fast").unwrap_or("susie_fast"), p("--seed", 1.0)? as u32, extra)?;
            run.max_iter = p("--max-iter", 100.0)? as usize;
            run.repeat = !a.flag("--no-repeat");
            let v = crate::susie::coloc_susie(&d1, &d2, p("--p1", 1e-4)?, p("--p2", 1e-4)?, p("--p12", 5e-6)?, p("--overlap-min", 0.5)?, !a.flag("--no-trim"), &mut run, &mut w);
            Ok(finish(w, v, a.get("--out"), "bf"))
        }
        "finemap-bf" => {
            a.check(&["--bf", "--p1", "--out"], &["--exact"])?;
            let v = finemap_bf(&read_bf_mode(a.need("--bf")?, exact)?, p("--p1", 1e-4)?);
            Ok(finish(w, v, a.get("--out"), "finemap-bf"))
        }
        "sensitivity" => {
            a.check(&["--summary", "--rule", "--npoints", "--out"], &["--exact"])?;
            let t = fast_base::Table::read(std::path::Path::new(a.need("--summary")?))?;
            let col = |n: &str| -> Result<f64, String> { t.col(n).and_then(|c| c.first()).map(|s| parse_exact(s)).ok_or_else(|| format!("the summary has no column '{n}' (it is the file written by `coloc_fast abf --out`)")) };
            let s = [col("nsnps")?, col("PP.H0.abf")?, col("PP.H1.abf")?, col("PP.H2.abf")?, col("PP.H3.abf")?, col("PP.H4.abf")?];
            let v = sensitivity(&s, &[col("p1")?, col("p2")?, col("p12")?], a.get("--rule").unwrap_or(""), p("--npoints", 100.0)? as usize, exact);
            Ok(finish(w, v, a.get("--out"), "sensitivity"))
        }
        _ => Err(format!("unknown command '{cmd}'")),
    }
}
