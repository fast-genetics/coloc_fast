// A prefix that is used again: the files of the earlier run never stay next to the output of this one
// (issue fast-genetics/skills#71, item 2).
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn run(args: &[&str]) -> Output { Command::new(env!("CARGO_BIN_EXE_coloc_fast")).args(args).output().unwrap() }
fn lbf(dir: &Path, name: &str, vars: [&str; 3], top: f64) -> String {
    let p = dir.join(name);
    std::fs::write(&p, format!("{}\t{}\t{}\tnull\n{top}\t0\t0\t0\n", vars[0], vars[1], vars[2])).unwrap();
    p.to_str().unwrap().to_string()
}

#[test]
fn a_summary_without_a_variant_table_removes_the_old_table() {
    let dir = scratch("stale_bf");
    let (a, b) = (lbf(&dir, "a.tsv", ["v1", "v2", "v3"], 5.0), lbf(&dir, "b.tsv", ["v1", "v2", "v3"], 6.0));
    let c = lbf(&dir, "c.tsv", ["w1", "w2", "w3"], 6.0);
    let out = dir.join("pair"); let out = out.to_str().unwrap();
    assert!(run(&["bf", "--bf1", &a, "--bf2", &b, "--out", out]).status.success());
    assert!(dir.join("pair.results.tsv").exists());
    // no variant in common: the summary is `nsnps NA` and there is no per-variant table
    assert!(run(&["bf", "--bf1", &a, "--bf2", &c, "--out", out]).status.success());
    assert_eq!(std::fs::read_to_string(dir.join("pair.summary.tsv")).unwrap(), "nsnps\nNA\n");
    assert!(!dir.join("pair.results.tsv").exists(), "the per-variant table of the earlier run is still there");
}

#[test]
fn a_run_that_stops_leaves_no_file_of_an_earlier_run() {
    let dir = scratch("stale_error");
    let case = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/abf_shared_rs");
    let (d1, d2) = (case.join("d1.tsv"), case.join("d2.tsv"));
    let out = dir.join("pair"); let out = out.to_str().unwrap();
    let call = |t1: &str| run(&["abf", "--type1", t1, "--type2", "quant", "--sdy1", "1", "--sdy2", "1", "--d1", d1.to_str().unwrap(), "--d2", d2.to_str().unwrap(), "--out", out]);
    assert!(call("quant").status.success());
    assert!(dir.join("pair.summary.tsv").exists() && dir.join("pair.results.tsv").exists());
    let r = call("binary");
    assert_eq!(r.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&r.stderr).contains("type must be quant or cc"));
    assert!(!dir.join("pair.summary.tsv").exists() && !dir.join("pair.results.tsv").exists(), "files of the earlier run look current");
}
