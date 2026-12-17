// The library tests load already rounded doubles. Cover the CLI's decimal input too.
// Regenerate the reference with validation/golden/make_bf_cli.R.
use std::path::Path;
use std::process::Command;

#[test]
fn bf_exact_reads_both_matrices_like_fread() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/bf_cli");
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("bf_cli");
    let cases: &[&[&str]] = &[
        &["finemap-bf", "--bf", "signals.tsv"],
        &["bf", "--bf1", "flat.tsv", "--bf2", "signals.tsv"],
        &["bf", "--bf1", "signals.tsv", "--bf2", "flat.tsv"],
    ];
    let expected = include_str!("bf_cli/expected.tsv");
    assert_eq!(expected.lines().count(), cases.len());
    for (args, line) in cases.iter().zip(expected.lines()) {
        let reference = probabilities(line);
        let run = |exact| {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_coloc_fast"));
            cmd.current_dir(&dir).args(*args).arg("--out").arg(&out);
            if exact { cmd.arg("--exact"); }
            let result = cmd.output().unwrap();
            assert!(result.status.success() && result.stderr.is_empty(), "{result:?}");
            let tsv = std::fs::read_to_string(out.with_extension("results.tsv")).unwrap();
            let row = tsv.lines().nth(2).unwrap().strip_prefix("b\t").unwrap();
            probabilities(row)
        };
        assert_eq!(run(true), reference, "{args:?}");
        let nearest = run(false);
        assert_ne!(nearest[0], reference[0], "{args:?}");
        assert_eq!(nearest[1], reference[1], "{args:?}");
    }
}

fn probabilities(row: &str) -> Vec<u64> {
    row.split('\t').map(|s| s.parse::<f64>().unwrap().to_bits()).collect()
}

#[test]
fn abf_exact_scales_like_fread() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/bf_cli");
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("abf_decimal");
    let result = Command::new(env!("CARGO_BIN_EXE_coloc_fast"))
        .current_dir(dir)
        .args(["abf", "--d1", "abf.tsv", "--d2", "abf.tsv", "--type1", "cc", "--type2", "cc", "--exact", "--out"])
        .arg(&out).output().unwrap();
    assert!(result.status.success() && result.stderr.is_empty(), "{result:?}");
    let tsv = std::fs::read_to_string(out.with_extension("results.tsv")).unwrap();
    let mut rows = tsv.lines();
    let z = rows.next().unwrap().split('\t').position(|col| col == "z.df1").unwrap();
    let observed: Vec<_> = rows.map(|line| line.split('\t').nth(z).unwrap().parse::<f64>().unwrap().to_bits()).collect();
    let expected: Vec<_> = include_str!("bf_cli/z.tsv").lines().map(|v| v.parse::<f64>().unwrap().to_bits()).collect();
    assert_eq!(observed, expected);
}
