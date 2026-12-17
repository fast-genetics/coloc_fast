# Validation of coloc_fast

We compare exact mode (`--exact`) with coloc 5.2.3 in R on public and synthetic data.
The table below records the bundled function tests and the original public campaign.
The comparisons apply to the inputs, fields and platforms described here.

## Results

| What was compared with coloc 5.2.3 | How much | Identical | Different |
|---|---:|---:|---:|
| Bundled answer key: `coloc.abf`, `finemap.abf`, `check_dataset` | 392 calls | 392 | **0** |
| Bundled answer key: `coloc.bf_bf`, `finemap.bf` | 72 calls | 72 | **0** |
| Bundled answer key: `sensitivity` | 20 calls | 20 | **0** |
| Bundled answer key: `coloc.susie`, the two SuSiE fits by susie_fast 2.2.0 | 41 calls | 41 | **0** |
| Public campaign: 800 GWAS loci against every gene of three tissues, summary of `coloc.abf` | 72,825 pairs | 72,825 | **0** |
| The same pairs, MD5 digests of the per-variant tables and warnings | 72,825 pairs | 72,825 | **0** |
| The hard case: the MHC in 24 windows | 5,570 pairs | 5,570 | **0** |
| `coloc.susie` on public data with LD from 1000 Genomes: the summary, the per-variant posteriors (266,273) and the warnings | 182 pairs (398 pairs of credible sets) | 182 | **0** |

Of the 525 calls of the bundled key, 61 stop with an error in the original. The Rust
functions return the same messages. Nine more calls of the key give a prior per
variant to `coloc.bf_bf`, which coloc 5.2.3 does not turn into five probabilities
([COLOC_NOTES.md](COLOC_NOTES.md), point 2); they are not ported and not counted.

The other ways through coloc_fast, on the 72,825 pairs:

| Check | Result |
|---|---|
| The plain path (`COLOC_FAST_PLAIN=1`: the general `coloc.abf` on datasets with their names, no shortcut) against the fast path | the same output file |
| Four threads against one | the same output file, in both modes |
| The default mode against the exact mode | 66 pairs with another last digit, largest difference 3e-15; no other difference (see below) |

## The original

coloc 5.2.3 (CRAN, `coloc_5.2.3.tar.gz`, SHA-256
`259dbd9613d809aa60ad148f6e187249642510f0dbbd15a50b25588d9a426150`) and susieR 0.14.2 in
R 4.3.3 of Ubuntu 24.04, x86-64, with the reference BLAS and LAPACK 3.12.0, glibc 2.39, and
the locale `C.UTF-8`. This is the installation the shared library
[fast_core](https://github.com/fast-genetics/fast_core) is pinned to.
[`container/original/coloc_original.def`](../container/original/coloc_original.def) builds
it as an Apptainer image, without root:

```bash
apptainer build coloc_original.sif container/original/coloc_original.def
```

**The original against itself.** `coloc.abf` has no random numbers and no threads. What its
result depends on besides its input is the session: the collation of the locale, which
decides the order of the rows that `merge()` returns, and the functions `exp`, `log` and
`pnorm` of the C library and of R. The reference uses the versions and locale above. The two runs
of the public campaign with the original (one with digests, one timed, hours apart) gave the
same 72,825 summaries.

## What is compared

**Bundled functions.** `tests/golden.rs` calls the Rust functions directly. The
fast_core test harness compares each returned list or data frame with the saved R
answer, including hexadecimal doubles, ordered warnings and any error message. It
reports the first differing line. These checks exercise the functions separately from
the command-line readers and writers.

**Command line.** `abf` includes the three scalar priors in its summary. The `bf`,
`finemap-bf` and `susie` commands write the summary and any per-variant results
with `--out`. Their summaries omit the separate `priors` element of the R object.
Record the supplied values or defaults alongside the output. In
[`r/coloc_fast.R`](../r/coloc_fast.R), the wrappers for `bf` and `susie` reconstruct
the scalar priors from their arguments when a results table exists.

**Public batch campaign.** `validation/public/compare.py` checks each locus, tissue and
gene for matching status and, on error, the message. For successful pairs it compares
the number of joined variants, all bits of the five posterior probabilities and three
priors, and the warning count. Use `--require-digests` to require an MD5 for the whole
per-variant table and, if there are warnings, their MD5. Both inputs must supply these
digests. Runs without digests check the summaries and warning counts only.

## Platforms

Linux x86-64 is the reference platform, and everything above was run there. A release holds
the binary for it and an Apptainer image; on Linux arm64, macOS on Apple silicon and Windows
x86-64 coloc_fast is built from source. What is known about those platforms:

* The sums use integer arithmetic to reproduce R's long-double sums. fast_core supplies
  the maths functions and collation table. The bundled comparisons use no numerical
  tolerance. The native results below apply only to the versions and cases tested.
* The only code of coloc_fast's own that depends on the platform is reading a file at an
  offset (`src/pread.rs`: `read_at` on Unix, `seek_read` on Windows). It has no vector or
  assembly code, so there is no portable path to test beside it.
* Last run on all four platforms: versions 0.1.0 and 0.1.1. For each, the release workflow of
  that time built coloc_fast natively on Linux x86-64, Linux arm64, macOS on Apple silicon and
  Windows x86-64 and ran the bundled key and `selftest` there: 484 of the 525 calls and the
  order of 6,107 names, all identical to the reference's bits. The 41 `susie_*` calls and the
  public `coloc.susie` pairs were run on Linux x86-64 only: they need the susie_fast program,
  which those workflows did not have. What `susie` adds on top of susie_fast's fits is
  `coloc.bf_bf`, whose cases (`bf_*`) were run on all four platforms. The platform statement
  of susie_fast itself is in [its README](https://github.com/fast-genetics/susie_fast#install).
* **Since v0.1.2 the repository's workflows run on Linux x86-64 only.** For the
  other targets, check compilation from Linux x86-64 with
  `cargo check --release --tests --target aarch64-unknown-linux-gnu` (and
  `aarch64-apple-darwin`, `x86_64-pc-windows-msvc`), which [AGENTS.md](../AGENTS.md) asks for
  before a change is pushed. That finds code that does not compile there and is weaker than
  running the tests there: it says nothing about the numbers. So no version after 0.1.1 is
  called tested on all platforms.
* `selftest` (nine calls and the order of 6,107 names, every bit) and `cargo test --release`
  (all 525 calls with `susie_fast` available) check a build on the machine where it is made.

## The bundled answer key

`tests/golden`, made by [`validation/golden/make_golden.R`](../validation/golden/make_golden.R)
inside the container of the original, contains only synthetic inputs. The bundled function
tests read the saved answers without needing R. Separate R wrapper tests require `Rscript`.

| Group | Cases | What they cover |
|---|---:|---|
| `abf_*` | 36 | six kinds of signal (shared, distinct, none, weak, strong, extreme) with three styles of variant names; 13 calls each: `sdY` given or estimated, `quant` and `cc`, effects or p-values or one of each, priors, with and without positions, a common MAF. Tables that overlap in part and come in another order, with five styles of names. Positions that differ between the tables, positions as doubles. 10,050 variants, where the priors are adjusted. One, two and three variants. Unusual numbers (zero effects, tiny and huge variances, p-values down to 5e-324). Six sizes of the smallest p-value, which decide a warning and its text |
| `err_*` | 17 | missing values, duplicated names, MAF and p-values out of range, negative and zero variances, no common variant, infinite effects; and 24 calls with wrong arguments (no type, no `sdY`, no N, `s` out of range, priors of 0 and 1) |
| `finemap_*` | 5 | `finemap.abf` on four kinds of signal and on 10,050 variants |
| `bf_*` | 11 | `coloc.bf_bf` and `finemap.bf`: one to ten credible sets per trait, with and without the column `null`, partial and no overlap of the variants, trimming by `overlap.min`, flat, extreme and negative Bayes factors |
| `sens_*` | 4 | `sensitivity` with five rules, one of them empty |
| `susie_*` | 11 | `coloc.susie` on two traits with their LD matrix (120 to 400 variants, 300 or 400 people): a shared signal, distinct signals, two and three signals, no signal in one or in both traits, strong signals, and long blocks of near-perfect LD, whose credible sets have more than 100 variants so that susieR computes their purity on a random sample (two seeds); priors, trimming, `cc`, `sdY`, the second table in another order; `maxit` and `repeat_until_convergence` with a first fit too short to converge. These cases need the susie_fast program (`SUSIE_FAST=/path/susie_fast cargo test --release`; releases of susie_fast hold a binary); without it the test lists them as not run, which is what the CI of this repository does, as its jobs do not provide susie_fast |
| `collate` | 1 | R's own `order()` of 6,107 names, of pairs of name and position as `merge()` keys them, and `as.character()` of awkward numbers |

For each column with a stored `expected/input.*.txt` reference,
`python3 validation/golden/check_inputs.py tests/golden` checks that Python reads
the same doubles from the text as R used. All 771,116 values matched.

## The public campaign

**Data.** Four GWAS from the GWAS Catalog, harmonised tables: LDL cholesterol
(GCST90239658), triglycerides (GCST90239664), total cholesterol (GCST90239676) and coronary
artery disease (GCST90132314, a case-control study). eQTL summary statistics of GTEx v8 from
the eQTL Catalogue for three tissues: subcutaneous adipose (QTD000116), liver (QTD000266)
and whole blood (QTD000356). All bgzip-compressed and tabix-indexed.

**Loci.** 800 windows around the lead variants of the four GWAS, of 200 kb, 500 kb and 1 Mb
([`validation/public/loci.tsv`](../validation/public/loci.tsv), the loci of susie_fast's public campaign; 481 Mb in all).

**Pairs.** For every locus and tissue, every gene with eQTL statistics in the window: one
call of `coloc.abf` per gene, if at least 50 of its variants are also in the GWAS. That is
72,825 pairs, with 50 to several thousand common variants each.

**The pipeline in R** ([`validation/public/stock_pipeline.R`](../validation/public/stock_pipeline.R)),
which the batch command reproduces rule for rule:

* a window is read from each table with `tabix` and `data.table::fread`;
* rows with a missing effect or standard error, a standard error of 0, or an allele
  frequency of 0 or 1 are left out;
* a variant is named `chromosome:position:ref:alt` as the eQTL table has it; a GWAS row
  takes that name if its two alleles match in either order; a name that occurs twice in a
  dataset is kept once (the first row);
* GWAS dataset: `beta`, `varbeta` (the squared standard error), `MAF` (the smaller of the
  effect allele frequency and its complement), `N` (the largest `n` of the window),
  `type = "cc"` if the table has a column `cases`, else `"quant"`; `sdY` is not given, so
  coloc estimates it;
* gene dataset: `beta`, `varbeta`, `MAF`, `N` (half the largest allele number), `type = "quant"`;
* `coloc.abf(dataset1, dataset2)` with the default priors.

## `coloc.susie` on public data

**Pairs.** From the pairs of the campaign above, those where `coloc.abf` puts more than 0.8
on a signal in both traits (H3 + H4) with 300 to 1,500 common variants, taken at even steps:
240 pairs of a GWAS locus and a gene ([`validation/public/susie_pairs.tsv`](../validation/public/susie_pairs.tsv)).
The variants are those in the GWAS window, the gene's table and the LD panel, at most 1,000
by position (266 to 975 per pair). LD: the 633 European samples of the 1000 Genomes
high-coverage panel on GRCh38, by `susie_fast ld` (plink2's correlation), written as text.
`validation/public/susie_prep.py` writes these inputs.

**Which pairs were run.** `runsusie()` repeats a fit that has not converged with 100 times
the iterations, without an end ([COLOC_NOTES.md](COLOC_NOTES.md), point 4). In 58 of the 240
pairs a fit does not converge within 10,000 iterations (found with susie_fast); R spent more
than 20 minutes on one of them without returning. These 58 were left out, so the comparison
is on the 182 pairs the original finishes; 11 of them need the second round of 10,000.

**Result.** `coloc.susie(dataset1, dataset2)` in R after `set.seed(1)`
(`validation/public/susie_pipeline.R`) against `coloc_fast susie --exact --seed 1`
(`susie_fast_run.sh`), compared by `susie_compare.py`: all 182 identical. That is 146 pairs
with credible sets in both traits (398 pairs of credible sets with their hits, five
posteriors and indices, and 266,273 per-variant posteriors, every bit) and 36 where a trait
has none (`nsnps = NA` in both); the warnings of 34 pairs have the same text.

**What is not passed on.** Of susieR's warnings, the one about convergence is. Its warning
that an LD matrix is not symmetric is not (the numbers are susieR's all the same).

## The two modes compared

The default mode differs from the exact mode in three named ways. Counted on the 72,825
pairs of the campaign (`validation/public/compare_modes.py`) and on the bundled key:

| Change | What differs | Runs that differ | Largest difference | Discrete differences |
|---|---|---:|---:|---:|
| Numbers are read as the nearest double, not as `fread` reads them | inputs by one unit in the last place, in about one number in a few thousand | 66 of 72,825 pairs | 3e-15 in a posterior probability (relative 3e-14) | 0 |
| The joined rows stay in the order of the first dataset instead of R's order of names | the order of the rows of the per-variant table, and the order of the sums | 0 of 72,825 pairs (added to the first change, the same 66 differ) | 0 | 0 |
| The grid of `sensitivity()` runs from `p1*p2` to `min(p1, p2)` exactly | the grid; whether the call stops | 4 of 16 calls of the bundled key stop in exact mode and run by default | not comparable | the stop itself |

For `susie`, the default mode differs from the exact mode only in how numbers are read; the
fits are susie_fast's exact mode in both. A SuSiE fit runs many iterations on those numbers,
so the last digits move further than in `coloc.abf`: on the 182 public pairs, 41 have a
posterior that differs, by at most 1.4e-9, and none has another credible set, hit or number
of rows.

These maxima describe the tested pairs. If a downstream analysis uses a threshold near
a reported posterior, use `--exact` to reproduce the reference calculation.

## Held-out review

On 17 December 2026 a fast-genetics maintainer directed a fresh GPT-6
session in Codex to review the published Linux x86-64 version 0.1.3
(`041fbd8`). The port history credits Claude Opus 5.5 in Claude Code.
Separate agents implemented fixes after the first verdict. The reviewer
checked the patches and replayed both modes.

[The locked manifest](../validation/heldout/2026-12-17/manifest) has SHA-256
`546b853fc385eaef1a6f344614b5f3cfef50f5177edb4cbb135e0f11d5447a0c`.
It was [posted before execution](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812682833).
The [first result](https://github.com/fast-genetics/skills/issues/111#issuecomment-7812737755)
stands. See the [scripts and replay instructions](../validation/heldout/2026-12-17/)
for input generation, commands, reference conditions, per-call hashes and
first differences. No input TSV matched a bundled golden input by SHA-256,
so no complete call was already in that key.

The set includes public triglyceride, HDL and coronary disease estimates,
two simulated traits, randomized priors, reordered variants, allele swaps,
missing and extreme values, truncated input, and chained sensitivity calls.
The reference used the original recipe in Docker, with data.table 1.14.10.
Seven repeated calls gave identical files. A changed byte in a copy of the
first simulated summary failed at row 1, nsnps.

| Command | Calls | Exact matches in 0.1.3 | Exact matches after fixes |
|---|---:|---:|---:|
| abf | 1,091 | 1,090 | 1,090 |
| finemap | 281 | 279 | 281 |
| bf | 320 | 318 | 320 |
| finemap-bf | 160 | 158 | 160 |
| sensitivity | 40 | 37 | 40 |
| susie | 150 | 150 | 150 |
| batch | 6 | 6 | 6 |
| **Total** | **2,048** | **2,038** | **2,047** |

These counts cover CLI fields, row order, binary64 values, exits and
ordered warnings and errors. The batch checks include matched pairs, priors,
counts and the requested digests. The R list also has a priors element on
624 calls where the bf, finemap-bf or susie CLI writes only the summary and
results tables. Counting these as missing gives 1,418 full matches before
and 1,423 after fixes. Four of the 624 also had numerical differences.
Those priors are the scalar inputs or their defaults. No output columns
were added for them.

* `twoBF88`, `twoBF236`, `singlebf351` and `singlebf381` differed in
  per-variant posterior bits. Their summaries matched. The exact matrix
  reader now uses fread rounding. The shared reader also rounds the reciprocal
  power of ten before multiplication, as in the pinned fread. With beta
  10.927454 and variance 1, the ABF z score also differed by one bit.
  The neighbouring 10.927455 matched. The reader still uses nearest-double
  conversion outside its implemented decimal scaling range of ±27.
* `grid30`, `grid62` and `grid94` stopped for both programs. When both the
  prior and the grid were invalid the CLI reported the grid first. It now
  reports the original prior error first.
* `tail0` (1e-420) now reproduces fread's character-column error in exact
  mode. Default mode reads zero and rejects it. `tail5` (2.1) now emits
  the missing NaN warning in both modes.
* `cut` remains different. R's fread warns, drops the truncated last row
  and proceeds. The CLI rejects the malformed file with status 2 as documented.
  The case stays in the denominator.

Default matched unmodified R on 1,976 calls before and 1,977 after fixes.
The only changed default output in the set was the warning on `tail5`.
Exact and default differed on 68 calls before and 70 after fixes. A separate
R calculation with nearest-double parsing, first-table order and corrected
grid bounds accounted for the default results apart from the refusal of
`cut` and the original missing warning. This calculation never supplied
the frozen answers.

Two additional checks exposed problems outside the 2,048 calls. A failed
batch pair wrote its message into n1. It now has a complete row with the
message in its named column, and the next pair still runs. The public
comparisons accepted a missing digest, duplicate pairs or a changed SuSiE
summary without a failing exit. The validators now reject those cases.
Run `python3 validation/public/test_comparisons.py` for the negative controls.

## Running it

The bundled key, without R:

```bash
SUSIE_FAST=/path/to/susie_fast cargo test --release      # 525 calls against the stored results of the original (484 without susie_fast)
target/release/coloc_fast selftest
python3 validation/golden/check_inputs.py tests/golden
python3 validation/public/test_comparisons.py
```

The public campaign needs the container of the original (or R 4.3.3 with coloc 5.2.3 and
data.table), tabix, and about 15 GB for the seven tables (`validation/public/01_download.sh <dir>` fetches them
and writes the two lists):

```bash
# loci.tsv: region_id chr start end sumstats      datasets.tsv: tissue path
apptainer exec coloc_original.sif Rscript validation/public/stock_pipeline.R loci.tsv datasets.tsv stock.tsv 1 800 digest
coloc_fast batch --loci loci.tsv --datasets datasets.tsv --out fast.tsv --exact --digest
python3 validation/public/compare.py stock.tsv fast.tsv --require-digests
coloc_fast batch --loci loci.tsv --datasets datasets.tsv --out default.tsv
coloc_fast batch --loci loci.tsv --datasets datasets.tsv --out exact.tsv --exact
python3 validation/public/compare_modes.py exact.tsv default.tsv
# coloc.susie: needs the LD panel as PLINK files per chromosome, susie_fast and numpy
python3 validation/public/susie_prep.py exact.tsv loci.tsv datasets.tsv 'panel_chr{chr}' susie_fast in 240 1000
apptainer exec coloc_original.sif Rscript validation/public/susie_pipeline.R in r
bash validation/public/susie_fast_run.sh coloc_fast susie_fast in fast --exact
python3 validation/public/susie_compare.py in/pairs.tsv r fast
```

The bundled key is rebuilt with `Rscript validation/golden/make_golden.R tests/golden`
inside the container.
