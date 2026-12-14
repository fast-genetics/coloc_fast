// r/coloc_fast.R against the stored outcomes of coloc 5.2.3 (tests/r/expected.tsv). Needs R, not coloc;
// without Rscript the test says so and passes.
use std::path::Path;
use std::process::Command;

#[test]
fn the_r_functions_decide_and_return_as_coloc_does() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let out = match Command::new("Rscript").arg("--vanilla").arg(root.join("tests/r/wrapper_test.R")).arg(env!("CARGO_BIN_EXE_coloc_fast")).arg(root.join("tests/r")).output() {
        Ok(o) => o,
        Err(_) => { eprintln!("Rscript not found: the R functions were not tested"); return; }
    };
    let text = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success(), "{text}");
    eprintln!("{text}");
}
