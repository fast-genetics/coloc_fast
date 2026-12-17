// The status and diagnostic text come from validation/golden/make_diagnostics.R.
use std::process::Command;

#[test]
fn diagnostics_match_fread_and_coloc() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("diagnostics");
    std::fs::create_dir_all(&dir).unwrap();
    let mut failures = Vec::new();
    for line in include_str!("diagnostics.tsv").lines() {
        let fields: Vec<_> = line.split('\t').collect();
        let [method, input, status, text] = fields[..] else { panic!("bad fixture {line}") };
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_coloc_fast"));
        cmd.args([method, "--exact"]);
        match method {
            "finemap" => {
                let path = dir.join("p.tsv");
                std::fs::write(&path, format!("snp\tpvalues\tMAF\na\t{input}\t0.2\nb\t0.5\t0.4\n")).unwrap();
                cmd.args(["--type", "cc", "--n", "1624", "--s", "0.2", "--d"]).arg(path);
            }
            "sensitivity" => {
                let path = dir.join("summary.tsv");
                std::fs::write(&path, format!(
                    "nsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf\tp1\tp2\tp12\n\
                     11\t0.5\t0.125\t0.125\t0.125\t0.125\t1e-4\t2e-5\t{input}\n"
                )).unwrap();
                cmd.args(["--rule", "H4 > 0.5", "--summary"]).arg(path);
            }
            _ => panic!("unknown method {method}"),
        }
        let actual = cmd.output().unwrap();
        let expected = if text == "-" { String::new() } else { text.replace("\\n", "\n") + "\n" };
        if actual.status.code() != Some(status.parse().unwrap()) || actual.stderr != expected.as_bytes() {
            failures.push(format!("{method} {input}: expected {status} {expected:?}, got {:?} {:?}",
                                  actual.status.code(), String::from_utf8_lossy(&actual.stderr)));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn tiny_pvalues_do_not_override_effects() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("diagnostics_effects");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("effects.tsv");
    let run = |p: &str| {
        std::fs::write(&path, format!("snp\tbeta\tvarbeta\tpvalues\na\t0.8\t0.01\t{p}\nb\t0.2\t0.04\t0.5\n")).unwrap();
        Command::new(env!("CARGO_BIN_EXE_coloc_fast"))
            .args(["finemap", "--exact", "--type", "cc", "--d"]).arg(&path).output().unwrap()
    };
    let ordinary = run("0.01");
    assert!(ordinary.status.success());
    assert_eq!(run("1e-420"), ordinary);
}
