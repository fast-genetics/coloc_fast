// See validation/golden/make_batch_error.sh for the original's answers.
use std::path::Path;
use std::process::Command;

#[test]
fn failed_pair_has_a_message_and_the_next_pair_runs() {
    let out = Path::new(env!("CARGO_TARGET_TMPDIR")).join("batch_error.tsv");
    let expected = include_str!("batch_error/expected.tsv");
    let mut rows = expected.lines();
    let names: Vec<_> = rows.next().unwrap().split('\t').collect();
    for exact in [true, false] {
        for mode in ["fast", "plain", "digest"] {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_coloc_fast"));
            cmd.current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/batch_error"))
                .env_remove("COLOC_FAST_PLAIN")
                .args(["batch", "--loci", "loci.tsv", "--datasets", "datasets.tsv", "--out"])
                .arg(&out);
            if exact { cmd.arg("--exact"); }
            if mode == "plain" { cmd.env("COLOC_FAST_PLAIN", "1"); }
            if mode == "digest" { cmd.arg("--digest"); }
            assert!(cmd.status().unwrap().success());
            let output = std::fs::read_to_string(&out).unwrap();
            let mut lines = output.lines();
            let header: Vec<_> = lines.next().unwrap().split('\t').collect();
            assert_eq!(header.len(), names.len());
            assert_eq!(header.last(), Some(&"message"));
            // R puts message earlier in the header when the first pair fails.
            for row in rows.clone() {
                let want: Vec<_> = row.split('\t').collect();
                let got: Vec<_> = lines.next().unwrap().split('\t').collect();
                assert_eq!(got.len(), header.len(), "{mode}, exact={exact}");
                for (name, value) in names.iter().zip(want) {
                    let i = header.iter().position(|n| n == name).unwrap();
                    let omitted = mode != "digest" && name.ends_with("_md5") && value != "NA";
                    assert_eq!(got[i], if omitted { "-" } else { value }, "{mode}, exact={exact}, {name}");
                }
            }
            assert!(lines.next().is_none());
        }
    }
}
