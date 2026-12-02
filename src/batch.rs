// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! The batch command: every GWAS locus of a list against every gene of every QTL dataset that
//! has statistics in the locus, read straight from the tabix-indexed tables. The rules (which
//! rows are used, how variants are matched, what N is) are those of the R pipeline in
//! validation/public/stock_pipeline.R, which the exact mode reproduces pair for pair.
use crate::abf::{adjust_prior, checked_pair, finish, prepare, summary_of, Dataset, Prepared};
use crate::fread::{parse_exact, parse_fread};
use crate::rtext::{collatable, collate, format_r};
use crate::tabix::Tbi;
use fast_base::value::dump_lines;
use fast_base::{hex, Frame, Value, NA_REAL};
use md5::{Digest, Md5};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};

pub struct Options {
    pub digest: bool,
    pub min_common: usize,
    /// read numbers as data.table::fread does (the exact mode) or as the nearest double
    pub fread: bool,
    pub p1: f64,
    pub p2: f64,
    pub p12: f64,
}
struct Table {
    tbi: Tbi,
    file: File,
    header: Vec<String>,
}
impl Table {
    fn open(path: &str) -> Result<Table, String> {
        let file = File::open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
        let mut first = String::new();
        BufReader::new(flate2::read::MultiGzDecoder::new(File::open(path).map_err(|e| format!("cannot open {path}: {e}"))?))
            .read_line(&mut first).map_err(|e| format!("{path}: {e}"))?;
        Ok(Table { tbi: Tbi::load(path)?, file, header: first.trim_end_matches(['\n', '\r']).split('\t').map(|s| s.to_string()).collect() })
    }
    fn col(&self, name: &str, path: &str) -> Result<usize, String> {
        self.header.iter().position(|h| h == name).ok_or_else(|| format!("{path}: no column '{name}'"))
    }
}
fn na(s: &str) -> bool { s == "NA" || s.is_empty() }
fn md5_lines(lines: &[String]) -> String {
    let mut h = Md5::new();
    for l in lines { h.update(l.as_bytes()); h.update(b"\n"); }
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}
/// R's `max(x)`: NA if any element is missing.
fn max_or_na(x: impl Iterator<Item = f64>) -> f64 {
    let mut m = f64::NEG_INFINITY;
    for v in x { if v.is_nan() { return NA_REAL; } if v > m { m = v; } }
    m
}
fn dataset(snp: Vec<String>, pos: Vec<i32>, beta: Vec<f64>, varbeta: Vec<f64>, maf: Vec<f64>, n: f64, ty: &str) -> Dataset {
    let mut d = Dataset::default();
    d.set("snp", Value::str(snp)); d.set("position", Value::int(pos)); d.set("beta", Value::dbl(beta)); d.set("varbeta", Value::dbl(varbeta));
    d.set("MAF", Value::dbl(maf)); d.set("N", Value::dbl(vec![n])); d.set("type", Value::str(vec![ty]));
    d
}
fn lbf(p: &Prepared, name: &str) -> Vec<f64> {
    match p.df.as_ref().ok().and_then(|f| f.get(name)) { Some(Value::Dbl(v, _)) => v.clone(), _ => Vec::new() }
}

/// Runs the loci `first..=last` (1-based) of `loci_path` against the datasets of `datasets_path`
/// and writes one row per pair to `out_path`.
pub fn run(loci_path: &str, datasets_path: &str, out_path: &str, first: usize, last: Option<usize>, o: &Options) -> Result<(usize, usize), String> {
    let parse: fn(&str) -> f64 = if o.fread { parse_fread } else { parse_exact };
    let loci = fast_base::Table::read(std::path::Path::new(loci_path))?;
    let sets = fast_base::Table::read(std::path::Path::new(datasets_path))?;
    let need = |t: &fast_base::Table, c: &str, p: &str| t.col(c).cloned().ok_or_else(|| format!("{p}: no column '{c}'"));
    let (rid, chr, start, end, sumstats) = (need(&loci, "region_id", loci_path)?, need(&loci, "chr", loci_path)?, need(&loci, "start", loci_path)?, need(&loci, "end", loci_path)?, need(&loci, "sumstats", loci_path)?);
    let (tissue, path) = (need(&sets, "tissue", datasets_path)?, need(&sets, "path", datasets_path)?);
    let mut tables: HashMap<String, Table> = HashMap::new();
    let mut out = std::io::BufWriter::new(File::create(out_path).map_err(|e| format!("cannot write {out_path}: {e}"))?);
    let wr = |out: &mut std::io::BufWriter<File>, f: &[String]| -> Result<(), String> { writeln!(out, "{}", f.join("\t")).map_err(|e| e.to_string()) };
    wr(&mut out, &["region_id", "tissue", "gene", "status", "n1", "n2", "nsnps", "H0", "H1", "H2", "H3", "H4", "PP.H4", "priors", "n_warnings", "warnings_md5", "results_md5", "message"].map(String::from))?;
    let (mut n_pairs, mut n_loci) = (0usize, 0usize);
    let last = last.unwrap_or(rid.len()).min(rid.len());
    for li in first.saturating_sub(1)..last {
        let (lo, hi): (u64, u64) = (start[li].parse().map_err(|_| format!("{loci_path}: start '{}'", start[li]))?, end[li].parse().map_err(|_| format!("{loci_path}: end '{}'", end[li]))?);
        if !tables.contains_key(&sumstats[li]) { tables.insert(sumstats[li].clone(), Table::open(&sumstats[li])?); }
        let gt = &tables[&sumstats[li]];
        let p = &sumstats[li];
        let (c_chr, c_pos, c_ea, c_oa, c_b, c_se, c_f, c_n) = (gt.col("chromosome", p)?, gt.col("base_pair_location", p)?, gt.col("effect_allele", p)?, gt.col("other_allele", p)?,
            gt.col("beta", p)?, gt.col("standard_error", p)?, gt.col("effect_allele_frequency", p)?, gt.col("n", p)?);
        let cc = gt.header.iter().any(|h| h == "cases");
        // the GWAS rows of the window that the pipeline keeps
        let (mut g_k1, mut g_k2, mut g_pos, mut g_b, mut g_v, mut g_maf, mut g_n) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut g_lines = 0usize;
        gt.tbi.query_each(&gt.file, &chr[li], lo, hi, |line| {
            g_lines += 1;
            let f: Vec<&str> = std::str::from_utf8(line).map_err(|e| e.to_string())?.split('\t').collect();
            let get = |c: usize| f.get(c).copied().unwrap_or("");
            let (b, se, eaf) = (parse(get(c_b)), parse(get(c_se)), parse(get(c_f)));
            if na(get(c_b)) || na(get(c_se)) || na(get(c_f)) || b.is_nan() || se.is_nan() || eaf.is_nan() || !(se > 0.0) || !(eaf > 0.0 && eaf < 1.0) { return Ok(()); }
            g_k1.push(format!("{}:{}:{}:{}", get(c_chr), get(c_pos), get(c_oa), get(c_ea)));
            g_k2.push(format!("{}:{}:{}:{}", get(c_chr), get(c_pos), get(c_ea), get(c_oa)));
            g_pos.push(get(c_pos).parse::<i32>().map_err(|_| format!("{p}: position '{}'", get(c_pos)))?);
            g_b.push(b); g_v.push(se * se); g_maf.push(if 1.0 - eaf < eaf { 1.0 - eaf } else { eaf }); g_n.push(if na(get(c_n)) { f64::NAN } else { parse(get(c_n)) });
            Ok(())
        })?;
        if g_lines == 0 { continue; }
        n_loci += 1;
        for si in 0..tissue.len() {
            if !tables.contains_key(&path[si]) { tables.insert(path[si].clone(), Table::open(&path[si])?); }
            let et = &tables[&path[si]];
            let q = &path[si];
            let (e_gene, e_chr, e_pos, e_ref, e_alt, e_maf, e_b, e_se, e_an) = (et.col("molecular_trait_id", q)?, et.col("chromosome", q)?, et.col("position", q)?, et.col("ref", q)?, et.col("alt", q)?,
                et.col("maf", q)?, et.col("beta", q)?, et.col("se", q)?, et.col("an", q)?);
            let (mut x_key, mut x_pos, mut x_b, mut x_v, mut x_maf, mut x_an) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let mut genes: Vec<(String, Vec<usize>)> = Vec::new();
            let mut gene_at: HashMap<String, usize> = HashMap::new();
            let mut e_lines = 0usize;
            et.tbi.query_each(&et.file, &chr[li], lo, hi, |line| {
                e_lines += 1;
                let f: Vec<&str> = std::str::from_utf8(line).map_err(|e| e.to_string())?.split('\t').collect();
                let get = |c: usize| f.get(c).copied().unwrap_or("");
                let (b, se, maf) = (parse(get(e_b)), parse(get(e_se)), parse(get(e_maf)));
                if na(get(e_b)) || na(get(e_se)) || na(get(e_maf)) || b.is_nan() || se.is_nan() || maf.is_nan() || !(se > 0.0) || !(maf > 0.0 && maf < 1.0) { return Ok(()); }
                let k = *gene_at.entry(get(e_gene).to_string()).or_insert_with(|| { genes.push((get(e_gene).to_string(), Vec::new())); genes.len() - 1 });
                genes[k].1.push(x_key.len());
                x_key.push(format!("{}:{}:{}:{}", get(e_chr), get(e_pos), get(e_ref), get(e_alt)));
                x_pos.push(get(e_pos).parse::<i32>().map_err(|_| format!("{q}: position '{}'", get(e_pos)))?);
                x_b.push(b); x_v.push(se * se); x_maf.push(maf); x_an.push(if na(get(e_an)) { f64::NAN } else { parse(get(e_an)) });
                Ok(())
            })?;
            if e_lines == 0 { continue; }
            // the GWAS dataset for this tissue: each variant named as the QTL table names it
            let keys: HashSet<&str> = x_key.iter().map(|s| s.as_str()).collect();
            let mut seen: HashSet<&str> = HashSet::new();
            let mut keep = Vec::new();
            let mut gsnp: Vec<&str> = Vec::new();
            for i in 0..g_k1.len() {
                let s = if keys.contains(g_k1[i].as_str()) { g_k1[i].as_str() } else if keys.contains(g_k2[i].as_str()) { g_k2[i].as_str() } else { g_k1[i].as_str() };
                if seen.insert(s) { keep.push(i); gsnp.push(s); }
            }
            let d1 = dataset(gsnp.iter().map(|s| s.to_string()).collect(), keep.iter().map(|&i| g_pos[i]).collect(), keep.iter().map(|&i| g_b[i]).collect(), keep.iter().map(|&i| g_v[i]).collect(),
                             keep.iter().map(|&i| g_maf[i]).collect(), max_or_na(keep.iter().map(|&i| g_n[i])), if cc { "cc" } else { "quant" });
            let c1 = prepare(&d1, "1");
            let l1_all = lbf(&c1, "lABF.df1");
            // the key of the join (name and position) and the place of each GWAS row in R's order of the keys
            let key1: Vec<String> = gsnp.iter().zip(&keep).map(|(s, &i)| format!("{s}\r{}", g_pos[i])).collect();
            let all_ascii = key1.iter().all(|k| collatable(k));
            let mut order: Vec<usize> = (0..key1.len()).collect();
            order.sort_by(|&a, &b| collate(&key1[a], &key1[b]));
            let mut rank = vec![0usize; key1.len()];
            for (r, &i) in order.iter().enumerate() { rank[i] = r; }
            let at1: HashMap<&str, usize> = key1.iter().enumerate().map(|(i, k)| (k.as_str(), i)).collect();
            let gset: HashSet<&str> = gsnp.iter().copied().collect();
            for (gene, rows) in &genes {
                let mut seen2: HashSet<&str> = HashSet::new();
                let rows: Vec<usize> = rows.iter().copied().filter(|&r| seen2.insert(x_key[r].as_str())).collect();
                let n_common = rows.iter().filter(|&&r| gset.contains(x_key[r].as_str())).count();
                if n_common < o.min_common { continue; }
                n_pairs += 1;
                let d2 = dataset(rows.iter().map(|&r| x_key[r].clone()).collect(), rows.iter().map(|&r| x_pos[r]).collect(), rows.iter().map(|&r| x_b[r]).collect(), rows.iter().map(|&r| x_v[r]).collect(),
                                 rows.iter().map(|&r| x_maf[r]).collect(), max_or_na(rows.iter().map(|&r| x_an[r])) / 2.0, "quant");
                let c2 = prepare(&d2, "2");
                let mut w = Vec::new();
                let head = vec![rid[li].clone(), tissue[si].clone(), gene.clone()];
                let result = (|| -> Result<([f64; 6], [f64; 3], String), String> {
                    let (df1, df2) = checked_pair(&c1, &c2, &mut w)?;
                    let p1 = adjust_prior(o.p1, df1.nrow(), "1", &mut w);
                    let p2 = adjust_prior(o.p2, df2.nrow(), "2", &mut w);
                    if !all_ascii { return Err("a variant name has a character outside ASCII: the order R gives to such names is not ported".into()); }
                    let mut pairs: Vec<(usize, usize)> = rows.iter().enumerate().filter_map(|(j, &r)| at1.get(format!("{}\r{}", x_key[r], x_pos[r]).as_str()).map(|&i| (i, j))).collect();
                    pairs.sort_by_key(|p| rank[p.0]);
                    let (i1, i2): (Vec<usize>, Vec<usize>) = pairs.into_iter().unzip();
                    if o.digest {
                        let by = vec!["snp".to_string(), "position".to_string()];
                        let v = finish(df1, df2, &i1, &i2, &by, p1, p2, o.p12, &mut w)?;
                        let Value::List(items) = v else { return Err("internal".into()) };
                        let get = |n: &str| items.iter().find(|(k, _)| k == n).map(|(_, v)| v.clone()).unwrap();
                        let (Value::Dbl(s, _), Value::Dbl(pr, _), Value::Frame(res)) = (get("summary"), get("priors"), get("results")) else { return Err("internal".into()) };
                        Ok(([s[0], s[1], s[2], s[3], s[4], s[5]], [pr[0], pr[1], pr[2]], md5_lines(&dump_lines("r", &Value::Frame(res)))))
                    } else {
                        let l2_all = lbf(&c2, "lABF.df2");
                        let l1: Vec<f64> = i1.iter().map(|&i| l1_all[i]).collect();
                        let l2: Vec<f64> = i2.iter().map(|&i| l2_all[i]).collect();
                        let (s, p12) = summary_of(&l1, &l2, p1, p2, o.p12, &mut w)?;
                        Ok((s, [p1, p2, p12], "-".to_string()))
                    }
                })();
                let _: Option<&Frame> = None;
                match result {
                    Err(e) => { let mut f = head; f.extend(["error".to_string(), e.replace('\n', "\\n")]); wr(&mut out, &f)?; }
                    Ok((s, pr, digest)) => {
                        let mut f = head;
                        f.extend(["ok".to_string(), gsnp.len().to_string(), rows.len().to_string(), format!("{}", s[0] as u64)]);
                        f.extend(s[1..].iter().map(|&v| hex(v)));
                        f.push(format_r(s[5], 6));
                        f.push(pr.iter().map(|&v| hex(v)).collect::<Vec<_>>().join(" "));
                        f.push(w.len().to_string());
                        f.push(if o.digest && !w.is_empty() { md5_lines(&w) } else { "-".to_string() });
                        f.push(digest);
                        f.push(String::new());
                        wr(&mut out, &f)?;
                    }
                }
            }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    Ok((n_loci, n_pairs))
}
