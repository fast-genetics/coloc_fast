// A p-value that a table stores as 0 (below the smallest double): what each route does with it.
use std::path::{Path, PathBuf};
use std::process::Command;

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The table with `f` applied to the fields of every row after the header.
fn rewrite(table: &str, f: &dyn Fn(&mut Vec<String>)) -> String {
    let mut out = String::new();
    for (i, line) in table.lines().enumerate() {
        let mut v: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
        if i > 0 { f(&mut v); }
        out.push_str(&v.join("\t"));
        out.push('\n');
    }
    out
}

#[test]
fn a_stored_p_value_of_0_changes_nothing_when_the_effects_are_given() {
    let dir = scratch("pvalue_zero");
    let case = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/abf_shared_rs");
    let d1 = std::fs::read_to_string(case.join("d1.tsv")).unwrap();
    let header: Vec<&str> = d1.lines().next().unwrap().split('\t').collect();
    assert_eq!(header, ["snp", "position", "beta", "varbeta", "MAF", "pvalues"]);
    std::fs::write(dir.join("zero.tsv"), rewrite(&d1, &|v| v[5] = "0".to_string())).unwrap();
    let run = |d1: &Path, out: &str, extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_coloc_fast"))
            .args(["abf", "--type1", "quant", "--type2", "quant", "--sdy2", "1", "--d1"])
            .arg(d1)
            .arg("--d2")
            .arg(case.join("d2.tsv"))
            .arg("--out")
            .arg(dir.join(out))
            .args(extra)
            .output()
            .unwrap()
    };
    // with beta and varbeta the column pvalues is not read: the same files, in both modes
    for (mode, tag) in [(&[][..], "default"), (&["--exact"][..], "exact")] {
        let args = [&["--sdy1", "1"][..], mode].concat();
        let (a, b) = (format!("stored_{tag}"), format!("zero_{tag}"));
        assert_eq!(run(&case.join("d1.tsv"), &a, &args).status.code(), Some(0));
        assert_eq!(run(&dir.join("zero.tsv"), &b, &args).status.code(), Some(0));
        for e in ["summary.tsv", "results.tsv"] {
            let f = |n: &str| std::fs::read(dir.join(format!("{n}.{e}"))).unwrap();
            assert!(f(&a).len() > 50 && f(&a) == f(&b), "{tag}: .{e} depends on the column pvalues");
        }
    }
    // without them z comes from the p-value, and one of 0 stops the call with coloc's message
    let only_p = |t: &str| {
        let mut out = String::new();
        for line in t.lines() {
            let v: Vec<&str> = line.split('\t').collect();
            out.push_str(&[v[0], v[1], v[4], v[5]].join("\t"));
            out.push('\n');
        }
        out
    };
    std::fs::write(dir.join("p_stored.tsv"), only_p(&d1)).unwrap();
    std::fs::write(dir.join("p_one_zero.tsv"), only_p(&rewrite(&d1, &|v| if v[0] == "rs5566343" { v[5] = "0".to_string() }))).unwrap();
    assert!(d1.contains("rs5566343\t"));
    assert_eq!(run(&dir.join("p_stored.tsv"), "p_stored", &["--n1", "5000"]).status.code(), Some(0));
    let stopped = run(&dir.join("p_one_zero.tsv"), "p_one_zero", &["--n1", "5000"]);
    assert_eq!(stopped.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&stopped.stderr).contains("pvalues should not be negative or exactly 0"));
}
