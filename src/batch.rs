// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
//! The batch command: every GWAS locus of a list against every gene of every QTL dataset that
//! has statistics in the locus, read straight from the tabix-indexed tables. The rules (which
//! rows are used, how variants are matched, what N is) are those of the R pipeline in
//! validation/public/stock_pipeline.R, which the exact mode reproduces pair for pair.
use crate::abf::{adjust_prior, checked_pair, finish, prepare, prepare_numeric, summary_of, Dataset, Numeric, Prepared};
use crate::fread::{parse_exact, parse_fread};
use fast_rstats::text::{collatable, collate, format_real, sort_key};
use crate::tabix::Tbi;
use fast_base::value::dump_lines;
use fast_base::{hex, Value, NA_REAL};
use md5::{Digest, Md5};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};

const HEADER: [&str; 18] = ["region_id", "tissue", "gene", "status", "n1", "n2", "nsnps", "H0", "H1", "H2", "H3", "H4", "PP.H4", "priors", "n_warnings", "warnings_md5", "results_md5", "message"];

/// Keep the numeric and digest fields missing when a pair fails, as in the R pipeline.
fn pair_error(row: &mut Vec<String>, message: &str) {
    row.push("error".into());
    row.resize(HEADER.len() - 1, "NA".into());
    row.push(message.replace('\n', "\\n"));
}

pub struct Options {
    pub digest: bool,
    pub threads: usize,
    /// no shortcuts: the general coloc.abf on datasets with their names (always so with `digest`)
    pub plain: bool,
    pub min_common: usize,
    /// the exact mode: numbers read as data.table::fread reads them, and the joined rows in the
    /// order of R's merge(); otherwise the nearest double, and the order of the GWAS table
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
/// A quick hash for the tables of names (the multiply-and-rotate of rustc's FxHasher): the
/// names are variant and gene identifiers of our own tables, not input to defend against.
#[derive(Default, Clone, Copy)]
pub struct Fx(u64);
impl std::hash::Hasher for Fx {
    fn finish(&self) -> u64 { self.0 }
    fn write(&mut self, bytes: &[u8]) {
        let mut b = bytes;
        while b.len() >= 8 { self.0 = (self.0.rotate_left(5) ^ u64::from_le_bytes(b[..8].try_into().unwrap())).wrapping_mul(0x517c_c1b7_2722_0a95); b = &b[8..]; }
        if !b.is_empty() { let mut t = [0u8; 8]; t[..b.len()].copy_from_slice(b); self.0 = (self.0.rotate_left(5) ^ u64::from_le_bytes(t)).wrapping_mul(0x517c_c1b7_2722_0a95); }
    }
    fn write_u8(&mut self, i: u8) { self.0 = (self.0.rotate_left(5) ^ i as u64).wrapping_mul(0x517c_c1b7_2722_0a95); }
}
type Map<K, V> = HashMap<K, V, std::hash::BuildHasherDefault<Fx>>;
type Set<K> = HashSet<K, std::hash::BuildHasherDefault<Fx>>;
/// The fields of a tab-separated line whose column numbers are in `want` (ascending), "" for a missing one.
fn fields<'a, const N: usize>(line: &'a [u8], want: &[usize; N], order: &[usize; N]) -> Result<[&'a str; N], String> {
    let mut out = [""; N];
    let (mut col, mut start, mut k) = (0usize, 0usize, 0usize);
    for tab in memchr::memchr_iter(b'\t', line).chain(std::iter::once(line.len())) {
        if col == want[order[k]] {
            out[order[k]] = std::str::from_utf8(&line[start..tab]).map_err(|e| e.to_string())?;
            k += 1;
            if k == N { break; }
        }
        col += 1; start = tab + 1;
    }
    Ok(out)
}
/// The order in which the wanted columns come in the file.
fn by_position<const N: usize>(want: &[usize; N]) -> [usize; N] { let mut o: [usize; N] = std::array::from_fn(|i| i); o.sort_by_key(|&i| want[i]); o }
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
    let last = last.unwrap_or(rid.len()).min(rid.len());
    let mut tables: HashMap<String, Table> = HashMap::new();
    for p in sumstats[first.saturating_sub(1).min(last)..last].iter().chain(path.iter()) { if !tables.contains_key(p) { tables.insert(p.clone(), Table::open(p)?); } }
    let tables = &tables;
    let mut out = std::io::BufWriter::new(File::create(out_path).map_err(|e| format!("cannot write {out_path}: {e}"))?);
    writeln!(out, "{}", HEADER.join("\t")).map_err(|e| e.to_string())?;
    let prof = std::env::var("COLOC_FAST_PROFILE").is_ok();
    crate::tabix::PROFILE.store(prof, std::sync::atomic::Ordering::Relaxed);
    // one locus: its rows of output, the number of pairs, whether the GWAS has statistics there, and the seconds per phase
    let locus = |li: usize| -> Result<(Vec<String>, usize, bool, [f64; 6]), String> {
        let mut lines: Vec<String> = Vec::new();
        let wr = |lines: &mut Vec<String>, f: &[String]| -> Result<(), String> { lines.push(f.join("\t")); Ok(()) };
        let out = &mut lines;
        let mut n_pairs = 0usize;
        let mut t = [0f64; 6];      // read GWAS, read QTL, GWAS dataset, gene dataset, join, result
        let mut clock = std::time::Instant::now();
        let mut lap = |k: usize, t: &mut [f64; 6]| { if prof { t[k] += clock.elapsed().as_secs_f64(); clock = std::time::Instant::now(); } };
        {
        let (lo, hi): (u64, u64) = (start[li].parse().map_err(|_| format!("{loci_path}: start '{}'", start[li]))?, end[li].parse().map_err(|_| format!("{loci_path}: end '{}'", end[li]))?);
        let gt = &tables[&sumstats[li]];
        let p = &sumstats[li];
        let (c_chr, c_pos, c_ea, c_oa, c_b, c_se, c_f, c_n) = (gt.col("chromosome", p)?, gt.col("base_pair_location", p)?, gt.col("effect_allele", p)?, gt.col("other_allele", p)?,
            gt.col("beta", p)?, gt.col("standard_error", p)?, gt.col("effect_allele_frequency", p)?, gt.col("n", p)?);
        let cc = gt.header.iter().any(|h| h == "cases");
        // the GWAS rows of the window that the pipeline keeps
        let (mut g_k1, mut g_k2, mut g_pos, mut g_b, mut g_v, mut g_maf, mut g_n) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut g_lines = 0usize;
        let gw = [c_chr, c_pos, c_ea, c_oa, c_b, c_se, c_f, c_n];
        let go = by_position(&gw);
        gt.tbi.query_each(&gt.file, &chr[li], lo, hi, |line| {
            g_lines += 1;
            let [f_chr, f_pos, f_ea, f_oa, f_b, f_se, f_f, f_n] = fields(line, &gw, &go)?;
            if na(f_b) || na(f_se) || na(f_f) { return Ok(()); }
            let (b, se, eaf) = (parse(f_b), parse(f_se), parse(f_f));
            if b.is_nan() || se.is_nan() || eaf.is_nan() || !(se > 0.0) || !(eaf > 0.0 && eaf < 1.0) { return Ok(()); }
            g_k1.push([f_chr, f_pos, f_oa, f_ea].join(":"));
            g_k2.push([f_chr, f_pos, f_ea, f_oa].join(":"));
            g_pos.push(f_pos.parse::<i32>().map_err(|_| format!("{p}: position '{f_pos}'"))?);
            g_b.push(b); g_v.push(se * se); g_maf.push(if 1.0 - eaf < eaf { 1.0 - eaf } else { eaf }); g_n.push(if na(f_n) { f64::NAN } else { parse(f_n) });
            Ok(())
        })?;
        lap(0, &mut t);
        if g_lines == 0 { return Ok((Vec::new(), 0, false, t)); }
        for si in 0..tissue.len() {
            let et = &tables[&path[si]];
            let q = &path[si];
            let (e_gene, e_chr, e_pos, e_ref, e_alt, e_maf, e_b, e_se, e_an) = (et.col("molecular_trait_id", q)?, et.col("chromosome", q)?, et.col("position", q)?, et.col("ref", q)?, et.col("alt", q)?,
                et.col("maf", q)?, et.col("beta", q)?, et.col("se", q)?, et.col("an", q)?);
            // every variant of the window gets a number the first time it is seen; `names` are their keys
            let (mut x_id, mut x_pos, mut x_b, mut x_v, mut x_maf, mut x_an): (Vec<u32>, Vec<i32>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) = Default::default();
            let mut names: Vec<String> = Vec::new();
            let mut id_of: Map<String, u32> = Map::default();
            let mut keybuf = String::new();
            let mut genes: Vec<(String, Vec<usize>)> = Vec::new();
            let mut gene_at: Map<String, usize> = Map::default();
            let mut e_lines = 0usize;
            let ew = [e_gene, e_chr, e_pos, e_ref, e_alt, e_maf, e_b, e_se, e_an];
            let eo = by_position(&ew);
            et.tbi.query_each(&et.file, &chr[li], lo, hi, |line| {
                e_lines += 1;
                let [f_gene, f_chr, f_pos, f_ref, f_alt, f_maf, f_b, f_se, f_an] = fields(line, &ew, &eo)?;
                if na(f_b) || na(f_se) || na(f_maf) { return Ok(()); }
                let (b, se, maf) = (parse(f_b), parse(f_se), parse(f_maf));
                if b.is_nan() || se.is_nan() || maf.is_nan() || !(se > 0.0) || !(maf > 0.0 && maf < 1.0) { return Ok(()); }
                let k = match gene_at.get(f_gene) { Some(&k) => k, None => { genes.push((f_gene.to_string(), Vec::new())); gene_at.insert(f_gene.to_string(), genes.len() - 1); genes.len() - 1 } };
                genes[k].1.push(x_id.len());
                keybuf.clear();
                for (i, part) in [f_chr, f_pos, f_ref, f_alt].iter().enumerate() { if i > 0 { keybuf.push(':'); } keybuf.push_str(part); }
                x_id.push(match id_of.get(keybuf.as_str()) { Some(&id) => id, None => { let id = names.len() as u32; names.push(keybuf.clone()); id_of.insert(keybuf.clone(), id); id } });
                x_pos.push(f_pos.parse::<i32>().map_err(|_| format!("{q}: position '{f_pos}'"))?);
                x_b.push(b); x_v.push(se * se); x_maf.push(maf); x_an.push(if na(f_an) { f64::NAN } else { parse(f_an) });
                Ok(())
            })?;
            lap(1, &mut t);
            if e_lines == 0 { continue; }
            if !(o.digest || o.plain) {
                // The fast path: variants are numbers, not names. Every variant of the QTL window gets
                // an id; a GWAS row takes the id of the name it would be given; the join is on ids.
                const NONE: u32 = u32::MAX;
                let mut g_row_of_id = vec![NONE; names.len()];
                let mut unmatched: Set<&str> = Set::default();
                let (mut keep, mut keep_id) = (Vec::new(), Vec::new());
                for i in 0..g_k1.len() {
                    match id_of.get(g_k1[i].as_str()).or_else(|| id_of.get(g_k2[i].as_str())) {
                        Some(&id) => if g_row_of_id[id as usize] == NONE { g_row_of_id[id as usize] = keep.len() as u32; keep.push(i); keep_id.push(id); },
                        None => if unmatched.insert(g_k1[i].as_str()) { keep.push(i); keep_id.push(NONE); },
                    }
                }
                let (gb, gv, gm): (Vec<f64>, Vec<f64>, Vec<f64>) = (keep.iter().map(|&i| g_b[i]).collect(), keep.iter().map(|&i| g_v[i]).collect(), keep.iter().map(|&i| g_maf[i]).collect());
                let c1 = prepare_numeric(&Numeric { beta: &gb, varbeta: &gv, maf: &gm, n: max_or_na(keep.iter().map(|&i| g_n[i])), quant: !cc }, "1");
                let l1_all = lbf(&c1, "lABF.df1");
                // the place of each matched GWAS row in R's order of the keys of the join (name and position)
                let matched: Vec<usize> = (0..keep.len()).filter(|&r| keep_id[r] != NONE).collect();
                let keys: Vec<String> = matched.iter().map(|&r| format!("{}\r{}", names[keep_id[r] as usize], g_pos[keep[r]])).collect();
                let all_ascii = keys.iter().all(|k| collatable(k));
                let mut order: Vec<usize> = (0..matched.len()).collect();
                if o.fread && all_ascii {
                    let sk: Vec<Vec<u8>> = keys.iter().map(|k| sort_key(k)).collect();
                    order.sort_unstable_by(|&a, &b| sk[a].cmp(&sk[b]));
                }
                let mut rank = vec![0u32; keep.len()];
                for (r, &m) in order.iter().enumerate() { rank[matched[m]] = r as u32; }
                lap(2, &mut t);
                let mut stamp = vec![NONE; names.len()];
                let (mut rows, mut xb, mut xv, mut xm, mut pairs, mut l1, mut l2): (Vec<usize>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<(u32, u32, u32)>, Vec<f64>, Vec<f64>) = Default::default();
                for (gi, (gene, all_rows)) in genes.iter().enumerate() {
                    rows.clear();
                    for &r in all_rows { let id = x_id[r] as usize; if stamp[id] != gi as u32 { stamp[id] = gi as u32; rows.push(r); } }
                    let n_common = rows.iter().filter(|&&r| g_row_of_id[x_id[r] as usize] != NONE).count();
                    if n_common < o.min_common { continue; }
                    n_pairs += 1;
                    xb.clear(); xv.clear(); xm.clear();
                    for &r in &rows { xb.push(x_b[r]); xv.push(x_v[r]); xm.push(x_maf[r]); }
                    let c2 = prepare_numeric(&Numeric { beta: &xb, varbeta: &xv, maf: &xm, n: max_or_na(rows.iter().map(|&r| x_an[r])) / 2.0, quant: true }, "2");
                    lap(3, &mut t);
                    let mut w = Vec::new();
                    let result = (|| -> Result<([f64; 6], [f64; 3]), String> {
                        let (_, df2) = checked_pair(&c1, &c2, &mut w)?;
                        let p1 = adjust_prior(o.p1, keep.len(), "1", &mut w);
                        let p2 = adjust_prior(o.p2, rows.len(), "2", &mut w);
                        if o.fread && !all_ascii { return Err("a variant name has a character outside ASCII: the order R gives to such names is not ported".into()); }
                        let Some(Value::Dbl(l2_all, _)) = df2.get("lABF.df2") else { return Err("internal".into()) };
                        pairs.clear();
                        for (j, &r) in rows.iter().enumerate() { let g = g_row_of_id[x_id[r] as usize]; if g != NONE { pairs.push((if o.fread { rank[g as usize] } else { g }, g, j as u32)); } }
                        pairs.sort_unstable();          // by place in R's order (exact mode) or by row of the GWAS table
                        l1.clear(); l2.clear();
                        for &(_, g, j) in pairs.iter() { l1.push(l1_all[g as usize]); l2.push(l2_all[j as usize]); }
                        lap(4, &mut t);
                        let (s, p12) = summary_of(&l1, &l2, p1, p2, o.p12, &mut w)?;
                        Ok((s, [p1, p2, p12]))
                    })();
                    lap(5, &mut t);
                    let mut f = vec![rid[li].clone(), tissue[si].clone(), gene.clone()];
                    match result {
                        Err(e) => pair_error(&mut f, &e),
                        Ok((s, pr)) => {
                            f.extend(["ok".to_string(), keep.len().to_string(), rows.len().to_string(), format!("{}", s[0] as u64)]);
                            f.extend(s[1..].iter().map(|&v| hex(v)));
                            f.push(format_real(s[5], 6));
                            f.push(pr.iter().map(|&v| hex(v)).collect::<Vec<_>>().join(" "));
                            f.extend([w.len().to_string(), "-".to_string(), "-".to_string(), String::new()]);
                        }
                    }
                    wr(out, &f)?;
                }
                continue;
            }
            // The plain path: the datasets as the R pipeline builds them, names and all, through
            // the general coloc.abf. It is what --digest needs, and what the fast path is checked against.
            // the GWAS dataset for this tissue: each variant named as the QTL table names it
            let x_key: Vec<&str> = x_id.iter().map(|&i| names[i as usize].as_str()).collect();
            let keys: HashSet<&str> = names.iter().map(|s| s.as_str()).collect();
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
            lap(2, &mut t);
            for (gene, rows) in &genes {
                let mut seen2: HashSet<&str> = HashSet::new();
                let rows: Vec<usize> = rows.iter().copied().filter(|&r| seen2.insert(x_key[r])).collect();
                let n_common = rows.iter().filter(|&&r| gset.contains(x_key[r])).count();
                if n_common < o.min_common { continue; }
                n_pairs += 1;
                let d2 = dataset(rows.iter().map(|&r| x_key[r].to_string()).collect(), rows.iter().map(|&r| x_pos[r]).collect(), rows.iter().map(|&r| x_b[r]).collect(), rows.iter().map(|&r| x_v[r]).collect(),
                                 rows.iter().map(|&r| x_maf[r]).collect(), max_or_na(rows.iter().map(|&r| x_an[r])) / 2.0, "quant");
                let c2 = prepare(&d2, "2");
                lap(3, &mut t);
                let mut w = Vec::new();
                let head = vec![rid[li].clone(), tissue[si].clone(), gene.clone()];
                let result = (|| -> Result<([f64; 6], [f64; 3], String), String> {
                    let (df1, df2) = checked_pair(&c1, &c2, &mut w)?;
                    let p1 = adjust_prior(o.p1, df1.nrow(), "1", &mut w);
                    let p2 = adjust_prior(o.p2, df2.nrow(), "2", &mut w);
                    if o.fread && !all_ascii { return Err("a variant name has a character outside ASCII: the order R gives to such names is not ported".into()); }
                    let mut pairs: Vec<(usize, usize)> = rows.iter().enumerate().filter_map(|(j, &r)| at1.get(format!("{}\r{}", x_key[r], x_pos[r]).as_str()).map(|&i| (i, j))).collect();
                    if o.fread { pairs.sort_by_key(|p| rank[p.0]); } else { pairs.sort_by_key(|p| p.0); }
                    let (i1, i2): (Vec<usize>, Vec<usize>) = pairs.into_iter().unzip();
                    lap(4, &mut t);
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
                lap(5, &mut t);
                match result {
                    Err(e) => { let mut f = head; pair_error(&mut f, &e); wr(out, &f)?; }
                    Ok((s, pr, digest)) => {
                        let mut f = head;
                        f.extend(["ok".to_string(), gsnp.len().to_string(), rows.len().to_string(), format!("{}", s[0] as u64)]);
                        f.extend(s[1..].iter().map(|&v| hex(v)));
                        f.push(format_real(s[5], 6));
                        f.push(pr.iter().map(|&v| hex(v)).collect::<Vec<_>>().join(" "));
                        f.push(w.len().to_string());
                        f.push(if o.digest && !w.is_empty() { md5_lines(&w) } else { "-".to_string() });
                        f.push(digest);
                        f.push(String::new());
                        wr(out, &f)?;
                    }
                }
            }
        }
    }
        Ok((lines, n_pairs, true, t))
    };
    // loci in pieces of 64: each piece on all threads, written in the order of the list
    let todo: Vec<usize> = (first.saturating_sub(1)..last).collect();
    let (mut n_pairs, mut n_loci, mut t) = (0usize, 0usize, [0f64; 6]);
    for piece in todo.chunks(64) {
        let done: Vec<Result<(Vec<String>, usize, bool, [f64; 6]), String>> = if o.threads > 1 {
            use rayon::prelude::*;
            piece.par_iter().map(|&li| locus(li)).collect()
        } else { piece.iter().map(|&li| locus(li)).collect() };
        for d in done {
            let (lines, np, any, tt) = d?;
            for l in lines { writeln!(out, "{l}").map_err(|e| e.to_string())?; }
            n_pairs += np; n_loci += any as usize;
            for k in 0..6 { t[k] += tt[k]; }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    if prof { let o = std::sync::atomic::Ordering::Relaxed; eprintln!("inflating: {:.2} s for {:.0} MB", crate::tabix::INFLATE_NS.load(o) as f64 / 1e9, crate::tabix::INFLATE_BYTES.load(o) as f64 / 1e6); }
    if prof { eprintln!("seconds: read GWAS {:.2}, read QTL {:.2}, GWAS dataset {:.2}, gene datasets {:.2}, join {:.2}, result {:.2}", t[0], t[1], t[2], t[3], t[4], t[5]); }
    Ok((n_loci, n_pairs))
}
