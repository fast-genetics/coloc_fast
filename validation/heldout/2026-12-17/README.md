# Independent review, 17 December 2026

These cases are spent. For a new review, start with new inputs.
See [the report](../../../docs/VALIDATION.md#held-out-review) and
[skills issue 111](https://github.com/fast-genetics/skills/issues/111).

## Recreate the evidence

Work here in a clean copy. Use Python 3.12 with NumPy 2.3.5, curl, and the
reference environment in [conditions.txt](conditions.txt). No private inputs
are needed. The generator takes triglyceride, HDL and coronary disease estimates
from the public Waterworth et al. example in CRAN MendelianRandomization
(`R/1Data.R`, with artificial row IDs). These are numerical tests across
28 independent variants, without any inference about a shared locus.
The other summary statistics come from the organisation's simulator, with
1,624 people, 1,024 variants, three populations and two traits. Both sources
are pinned by commit and SHA-256 in [prepare.sh](prepare.sh).

```sh
sh prepare.sh
apptainer build original.sif ../../../container/original/coloc_original.def
apptainer exec --bind "$PWD:/review" --pwd /review original.sif sh reference.sh
python3 freeze.py > regenerated
cmp manifest regenerated
sha256sum manifest
python3 control.py
```

The review used the same Ubuntu base and recipe via Docker. To run that way,
use the Ubuntu packages and R installations in the recipe and run
`sh reference.sh` with this directory mounted at `/review` as the working
directory. The script runs seven calls twice before the full set. Original
R results are saved as TSV with hexadecimal doubles, with the status and
condition text in a separate file. Each call includes its input paths. For
sensitivity the input is the preceding pair's summary. The manifest lists
every call, input, index and reference file. Regenerate the large files
instead of checking them into Git.

## Replay

Put the released Linux susie_fast 2.2.3 on PATH. Supply the path to the
Linux coloc_fast executable as the first argument. Use a fresh output
directory each time. Both modes are run on the same executable.

```sh
python3 replay.py /path/to/coloc_fast work/run
python3 compare.py work/run > replay.tsv
diff -u first.tsv replay.tsv
```

The TSV records per-call digests of the captured files including status and
stderr, followed by the first difference per file. Byte offsets start at zero,
data rows at one. `OK` means no difference for that comparison. The last column
compares the default mode with exact mode. The control changes a byte in a copy
of the expected SNP count and requires the comparator to locate it.

## Evidence and scope

| Run | Linux executable SHA-256 |
|---|---|
| Published v0.1.3 | `95ecc29b2c462649d177aa80f7def8457c18896872d27cd9567b89e38dc2f071` |
| Local v0.1.4 candidate, cargo build --release --locked | `da87d7de7612d126e2ee702fa0bb537b0b7f0f798582dc102de4729a94f4d829` |
| Published susie_fast v2.2.3 for both | `af3b2cc61994662163db8e1d277622a5da4685bccad908b9c60dfd45a792dc17` |

Both [first.tsv](first.tsv) and [candidate.tsv](candidate.tsv) use the same
[comparison](compare.py). Each mode has a per-call SHA-256 over the sorted
output suffixes and raw bytes including status and stderr. Compare the exact
and default hashes between files to identify changed calls. Files named
`fine.tsv` and `grid.tsv` in the R output map to the single CLI output
`CASE.tsv`. Batch warnings are represented by their count and, with
`--digest`, an MD5. The two synthetic input tables use a unique position
per variant. For the digest we add this position and use the QTL allele
order in each ID. The stock R pipeline was also checked on this pair.

For bf, finemap-bf and susie the CLI reports summary and results tables.
The separate scalar priors element of the R list is retained in the R
reference. The table comparison counts CLI fields. To check the omitted
element against the scalar arguments and identify every affected case,
and to check the requested batch digests and decimal display, run

```sh
python3 interface.py work/run > omissions
cmp omissions omissions.txt
```

The default mode has a separate diagnostic calculation. It uses Python's
nearest binary64 values, joins in the first table's order and sets both
grid endpoints explicitly. Run the R step inside the same reference container.

```sh
python3 defaults.py
apptainer exec --bind "$PWD:/review" --pwd /review original.sif Rscript work/nearest/diagnose.R work/diagnostic
python3 audit.py work/run
```

The remaining diagnostic differences are the deliberately truncated `cut`
and, on v0.1.3 only, the missing `tail5` warning. This calculation never
changes the manifest or substitutes for the exact calculation.

