// SPDX-License-Identifier: GPL-3.0-or-later
// Part of coloc_fast (https://github.com/fast-genetics/coloc_fast). See LICENSE and THIRD_PARTY.md.
use coloc_fast::batch;

const HELP: &str = "coloc_fast: colocalisation of two traits from summary statistics, the numbers of the R package coloc 5.2.3

  coloc_fast batch --loci LOCI.tsv --datasets DATASETS.tsv --out OUT.tsv [options]
      every GWAS locus of LOCI.tsv (region_id chr start end sumstats) against every gene of every
      QTL dataset of DATASETS.tsv (tissue path) that has statistics in the locus; coloc.abf per pair
      --exact            the result of the R pipeline, bit for bit (numbers read as fread reads them)
      --digest           also the MD5 of everything coloc.abf returns, per pair
      --first N --last M only these loci of the list (1-based)
      --threads N        loci side by side (default 1); the output does not depend on it
      --min-common N     pairs with fewer common variants are left out (default 50)
      --p1 X --p2 X --p12 X   the priors (defaults 1e-4, 1e-4, 1e-5)
  coloc_fast abf --d1 TABLE --d2 TABLE --type1 quant|cc --type2 quant|cc [--n1 N --s1 S --sdy1 SD ...2] [--p1 --p2 --p12] [--out PREFIX]
      coloc.abf() of two tables with the columns snp and beta, varbeta (or pvalues, MAF), optionally position, MAF, N
  coloc_fast finemap --d TABLE --type quant|cc [--n --s --sdy] [--p1] [--out PREFIX]           finemap.abf()
  coloc_fast bf --bf1 TABLE --bf2 TABLE [--p1 --p2 --p12 --overlap-min X --no-trim] [--out PREFIX]
      coloc.bf_bf() of two matrices of log Bayes factors (one column per variant, one row per credible set)
  coloc_fast susie --d1 TABLE --d2 TABLE --ld MATRIX [--ld2 MATRIX] --type1 .. --n1 N --n2 N [--p1 --p2 --p12 --overlap-min X --no-trim]
                   [--seed 1] [--max-iter 100] [--no-repeat] [--susie-fast PATH] [--susie-args '--L 5 ...'] [--out PREFIX]
      coloc.susie(): a SuSiE fit of each trait (by the susie_fast program, which must be on the PATH or named),
      then every pair of their credible sets. A fit that has not converged is run again with 100 times
      the iterations, without an end, as in coloc; --no-repeat stops with an error instead. MATRIX: the LD matrix as a table whose header names the variants
  coloc_fast finemap-bf --bf TABLE [--p1] [--out PREFIX]                                       finemap.bf()
  coloc_fast sensitivity --summary PREFIX.summary.tsv --rule 'H4 > 0.5' [--npoints 100] [--out PREFIX]
      the posteriors again over a grid of p12, and whether each passes the rule (the numbers of sensitivity())
  Warnings and errors are the original's, on standard error; exit status 1 where the original stops.
  --exact reads numbers as data.table::fread does; without --out the summary goes to standard output.
  coloc_fast selftest      a few bundled cases against the stored results of the original, on this machine
  coloc_fast version
";

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |n: &str| a.iter().position(|x| x == n).and_then(|i| a.get(i + 1)).cloned();
    let flag = |n: &str| a.iter().any(|x| x == n);
    let num = |n: &str, d: f64| get(n).map(|v| v.parse::<f64>().unwrap_or_else(|_| { eprintln!("coloc_fast: {n}: '{v}' is not a number"); std::process::exit(2) })).unwrap_or(d);
    match a.first().map(|s| s.as_str()) {
        Some("version") | Some("--version") => println!("coloc_fast {}", env!("CARGO_PKG_VERSION")),
        Some("selftest") => std::process::exit(coloc_fast::selftest::run()),
        Some("batch") => {
            let need = |n: &str| get(n).unwrap_or_else(|| { eprintln!("coloc_fast batch: {n} is required\n\n{HELP}"); std::process::exit(2) });
            let threads = (num("--threads", 1.0) as usize).max(1);
            rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().ok();
            let o = batch::Options { digest: flag("--digest"), threads: threads, plain: std::env::var("COLOC_FAST_PLAIN").is_ok(), min_common: num("--min-common", 50.0) as usize, fread: flag("--exact"), p1: num("--p1", 1e-4), p2: num("--p2", 1e-4), p12: num("--p12", 1e-5) };
            let first = num("--first", 1.0) as usize;
            let last = get("--last").map(|v| v.parse::<usize>().unwrap_or(usize::MAX));
            match batch::run(&need("--loci"), &need("--datasets"), &need("--out"), first, last, &o) {
                Ok((loci, pairs)) => eprintln!("coloc_fast: {pairs} pairs of {loci} loci"),
                Err(e) => { eprintln!("coloc_fast batch: {e}"); std::process::exit(2) }
            }
        }
        Some(cmd @ ("abf" | "finemap" | "bf" | "finemap-bf" | "susie" | "sensitivity")) => {
            match coloc_fast::cli::run(cmd, &coloc_fast::cli::Args(a.clone())) {
                Ok(status) => std::process::exit(status),
                Err(e) => { eprintln!("coloc_fast {cmd}: {e}"); std::process::exit(2) }
            }
        }
        _ => { print!("{HELP}"); if a.is_empty() || a[0] == "--help" || a[0] == "-h" || a[0] == "help" { } else { std::process::exit(2) } }
    }
}
