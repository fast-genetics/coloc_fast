# coloc_fast (notes for people, scripts and AI agents)

coloc_fast computes what the R package coloc 5.2.3 computes (colocalisation of two traits from
summary statistics) and gives the same numbers. Part 1 is how to use it, part 2 how to work
on this repository.

# Part 1: using the tool

## What of the original is here, and what is not

coloc_fast is not all of the R package coloc 5.2.3. It covers colocalisation of two traits,
with one causal variant or with SuSiE.

| Here | As |
|---|---|
| `coloc.abf()`, with `check_dataset()` and `process.dataset()` | `abf`, `batch` |
| `finemap.abf()` | `finemap` |
| `coloc.bf_bf()`, `finemap.bf()` | `bf`, `finemap-bf` |
| `coloc.susie()` with `runsusie()` (the fits by susie_fast) | `susie` |
| The numbers of `sensitivity()` | `sensitivity` |
| A pipeline over many loci and QTL datasets | `batch` |

| Not here | Why |
|---|---|
| The plots | presentation |
| `coloc.signals()`, `finemap.signals()` | the conditioning method that `coloc.susie()` replaced, with an answer key of its own to build |
| `findends()`, `findpeaks()` and the simulation helpers | not run at scale |
| A prior per variant | no defined result in coloc 5.2.3 |
| `back_calculate_lbf()`, `coloc.susie_bf()` | not ported so far |
| In `batch`, other table formats and other rules for matching variants | not options yet; bring the tables into the two formats |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of coloc is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## When to use it, and when coloc is fine

* **Many pairs read from tables** (GWAS loci against the genes of QTL datasets): use
  `coloc_fast batch`. It needs about 16 times less CPU time and 11 times less memory than a
  pipeline in R, and one command.
* **One pair, or a few hundred, already in an R session:** use coloc. A single call of
  `coloc.abf()` takes milliseconds; coloc_fast is not faster there, because starting a
  program and passing two tables costs as much.
* `coloc.susie()` is `coloc_fast susie`; it needs the susie_fast program beside it for the
  two SuSiE fits.
* Do not use it for `coloc.signals()` (conditioning and masking) or for plots: not ported.

## Get it

```bash
curl -L -o coloc_fast https://github.com/fast-genetics/coloc_fast/releases/latest/download/coloc_fast-x86_64-linux
chmod +x coloc_fast && ./coloc_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is
released. Build from source, which needs a Rust toolchain, and run `selftest`:

```bash
git clone https://github.com/fast-genetics/coloc_fast && cd coloc_fast
cargo build --release && target/release/coloc_fast selftest
```

The numbers are the reference's, with no tolerance: the bundled key and `selftest` gave the
reference's bits on all four platforms for 0.1.0 and 0.1.1, and nothing has been run there
since (docs/VALIDATION.md, "Platforms"). `selftest` compares every bit and says so. Containers:
`ghcr.io/fast-genetics/coloc_fast:X.Y.Z` and `coloc_fast-X.Y.Z-x86_64.sif` on the release
page; both hold susie_fast.

## The two modes

* **Default:** coloc's method with three changes: numbers are read as the nearest double,
  the joined variants stay in the order of the first table, and the grid of `sensitivity`
  is repaired. Results differ from coloc's in the last digit of a few pairs in a thousand.
* **`--exact`:** what coloc 5.2.3 returns in R, bit for bit, when its tables were read with
  `data.table::fread`. Use it to reproduce an existing analysis. Variant names must be ASCII.

## `batch`: many pairs

```bash
coloc_fast batch --loci loci.tsv --datasets datasets.tsv --out pairs.tsv --threads 8
```

* `loci.tsv` (tab-separated, with header): `region_id chr start end sumstats`. `sumstats` is
  a GWAS table in the harmonised format of the GWAS Catalog (columns `chromosome`,
  `base_pair_location`, `effect_allele`, `other_allele`, `beta`, `standard_error`,
  `effect_allele_frequency`, `n`; a column `cases` marks a case-control study),
  bgzip-compressed with its `.tbi` beside it.
* `datasets.tsv`: `tissue path`. `path` is a QTL table in the format of the eQTL Catalogue
  (`molecular_trait_id`, `chromosome`, `position`, `ref`, `alt`, `maf`, `beta`, `se`, `an`),
  bgzip and tabix.
* For every locus and dataset, every gene (`molecular_trait_id`) with at least
  `--min-common` (50) variants in common with the GWAS gets one row: `region_id tissue gene
  status n1 n2 nsnps H0 H1 H2 H3 H4 PP.H4 priors n_warnings ... message`. `H0` to `H4` are the
  posterior probabilities written with all their bits (C99 hexadecimal, `0x1.8p+1` is 3;
  `float.fromhex` in Python, `as.numeric` in R read them); `PP.H4` is H4 in decimal.
* `--exact`, `--threads N` (the output does not depend on it), `--first N --last M` (a part
  of the list), `--p1 --p2 --p12` (1e-4, 1e-4, 1e-5), `--digest` (also the MD5 of the whole
  per-variant table, slower).
* Rules of the pipeline (which rows are used, how variants are matched, what N is):
  [docs/VALIDATION.md](docs/VALIDATION.md#the-public-campaign). Other column names or
  another matching rule are not options yet: bring the tables into these formats.

## One call

```bash
coloc_fast abf --d1 gwas.tsv --d2 eqtl.tsv --type1 cc --type2 quant --n2 600 --out pair
coloc_fast finemap --d gwas.tsv --type quant --n 20000 --out fm
coloc_fast bf --bf1 lbf1.tsv --bf2 lbf2.tsv --out sets
coloc_fast susie --d1 gwas.tsv --d2 eqtl.tsv --ld ld.tsv --type1 quant --type2 quant --n1 20000 --n2 600 --out susie
coloc_fast finemap-bf --bf lbf1.tsv --out fm_sets
coloc_fast sensitivity --summary pair.summary.tsv --rule 'H4 > 0.5' --out sens
```

* A dataset is a tab-separated table with coloc's names for its columns: `snp`, and `beta`
  and `varbeta` (the variance, not the standard error) or `pvalues` and `MAF`; optionally
  `position`, `MAF`, `N`. The single values are options: `--type1 quant|cc`, `--n1`, `--s1`
  (share of cases), `--sdy1`, and the same with 2 (without a number for `finemap`).
* `abf` writes `PREFIX.summary.tsv` (nsnps, the five posteriors, the priors used) and
  `PREFIX.results.tsv` (the per-variant table of `coloc.abf`); without `--out` the summary
  goes to standard output.
* A prefix can be used again: what a run does not write, it removes. `susie` and `bf` write
  `PREFIX.results.tsv` only when there is a pair of credible sets; when there is none (the
  summary is `nsnps NA`), a `PREFIX.results.tsv` of an earlier run is removed. A run that stops
  (exit status 1) removes the files it would have written, so no output of an earlier run looks
  like the result of this one. A command line or file that is wrong (exit status 2) is
  refused before any file is touched.
* `bf` takes two matrices of log Bayes factors, one row per credible set and one column per
  variant (the header names them; a column `null` is allowed), as `coloc.bf_bf()` does.
  This is the step of `coloc.susie()` after the two SuSiE fits, for fits that exist already
  (`lbf_variable` of the credible sets, from susie_fast or susieR).
* `susie` is `coloc.susie()` whole: it fits each trait (`susie_rss` with z from `beta` and
  `varbeta`, the LD matrix and N, 100 iterations and more if it has not converged) and
  colocalises every pair of credible sets. `--ld` is the LD matrix as a table whose header
  names the variants (`--ld2` if the second trait has another). The fits are made by the
  susie_fast program (2.2.0 or newer): on the PATH, or `--susie-fast PATH`. `--seed` is
  `set.seed()` before the call (it matters only for credible sets of more than 100
  variants); `--susie-args '--L 5'` passes options to the fits. A fit that has not converged
  is run again with 100 times the iterations, without an end, as coloc does, and with a
  large GWAS and LD from a reference panel that happens: give `--max-iter 10000 --no-repeat`
  to get an error instead of a call that does not return.
* `sensitivity` gives the posteriors over a grid of `p12` and whether each passes the rule.
  A rule may hold `H0` to `H4`, numbers, `+ - * /`, comparisons, `&` and `|`.
* Numbers are written so that reading them gives the same double.

## From R

`source("r/coloc_fast.R")` gives `coloc_fast_abf(dataset1, dataset2, p1, p2, p12, exact)`,
`coloc_fast_finemap_abf()`, `coloc_fast_bf_bf()` and `coloc_fast_susie()`, which take what the
functions of coloc take, call the program and return what they return; it exists so that a
result can be checked from R (for single calls it is slower than coloc itself).

* **Inputs.** The rules of `check_dataset()` that a table would lose are applied to the lists
  before they are written, with coloc's messages: columns of unequal length (a scalar or a
  short vector is not recycled), `snp` as a factor, `MAF`, `beta`, `varbeta`, `pvalues` that are
  not numbers, a vector `s`. A vector `N` is recycled over the variants as coloc does. The one
  deliberate difference: a vector `sdY`, which coloc recycles over the variants, is refused
  (the program takes one number). The program makes the other checks.
* **Return value.** `coloc_fast_susie()` and `coloc_fast_bf_bf()` return what `coloc.susie()` and
  `coloc.bf_bf()` return: `summary` and `results` are `data.table`s (data frames if the
  data.table package is not installed), so `coloc::sensitivity()` takes them; when there is no
  pair of credible sets the value is the bare `data.table(nsnps = NA)`, so `is.null(res$summary)`
  is TRUE as with coloc. `tests/r/` holds what coloc 5.2.3 does on these inputs, made by
  `validation/golden/make_r_wrapper.R` in the container of the original, and `cargo test` checks
  the wrapper against it when R is installed (coloc itself is not needed).

## Exit status, warnings, errors

* 0: done. Warnings of coloc are printed on standard error as `Warning: ...`.
* 1: coloc would have stopped; its message is printed as `Error: ...`. In `batch` a pair
  that stops has `status` `error` and the message in its row, and the run goes on.
* 2: the command line or a file is wrong.

## Do not

* Do not give `varbeta` the standard error: it is the variance (coloc warns when the
  smallest p-value looks too large for that reason, and so does coloc_fast).
* Do not give `pvalues` and `MAF` in place of `beta` and `varbeta` when the table has the
  effects: a p-value stored as 0 (below the smallest double) stops the call, as in coloc.
  With `beta` and `varbeta` the column `pvalues` is not read.
* Do not expect a prior per variant: `--p1`, `--p2`, `--p12` are single numbers.
* Do not compare default-mode output with R bit for bit; use `--exact` for that.

# Part 2: improving this repository

## Build and test

```bash
./build.sh                      # cargo build --release, then selftest
cargo test --release            # the bundled answer key (tests/golden): 525 calls, every bit
```

No R is needed for the tests. The key is rebuilt, inside the container of the original
(`container/original/coloc_original.def`), with
`Rscript validation/golden/make_golden.R tests/golden`; nothing in `tests/golden` is edited
by hand.

## Which file holds what

| File | Holds |
|---|---|
| `src/abf.rs` | `check_dataset`, `process.dataset`, `coloc.abf`, `finemap.abf`; `prepare_numeric` is the same without text, for the batch command |
| `src/bf.rs` | `coloc.bf_bf`, `finemap.bf` |
| `src/sens.rs` | the numbers of `sensitivity`, the rule parser, glibc's `log10` |
| `src/susie.rs` | `runsusie` and `coloc.susie`: the fits by the susie_fast program, then `coloc.bf_bf` |
| `src/batch.rs` | the batch command: reading, the rules of the pipeline, the fast and the plain path, threads |
| `src/cli.rs`, `src/main.rs` | the single-call commands and the command line |
| `src/tabix.rs`, `src/pread.rs`, `src/fread.rs` | reading a window of a bgzip table; numbers as `fread` reads them |
| `src/selftest.rs` | `selftest`: cases of the key compiled into the program |
| `r/coloc_fast.R` | the functions for R |
| `tests/r/`, `tests/r_wrapper.rs`, `tests/stale_files.rs` | the R functions against the stored outcomes of coloc (inputs, `expected.tsv`, the script that made them: `validation/golden/make_r_wrapper.R`); files of an earlier run under the same `--out` prefix |
| `tests/golden.rs`, `tests/fread.rs`, `tests/pvalue.rs` | the comparison with the key (the `susie_*` cases need `SUSIE_FAST=/path/susie_fast` or susie_fast on the PATH, and are listed as not run without it); `fread` parsing; a p-value stored as 0 |
| `validation/golden/` | the scripts that make the key |
| `validation/public/` | the public campaign: download, the pipeline in R, the comparisons |
| `validation/bench/`, `validation/sampled.py` | the benchmarks; running a command with CPU time and memory sampled |
| `docs/` | VALIDATION, BENCHMARKS, COLOC_NOTES (errors of the original), DETAILS; `releases/vX.Y.Z.md` the notes of each version |

## Rules for a change

* **A change to a code path that affects results comes with the validation rerun:** `cargo
  test --release`, and for `src/abf.rs`, `src/batch.rs`, `src/fread.rs`, `src/susie.rs` and
  `src/tabix.rs` the public campaign in exact mode (`docs/VALIDATION.md`, "Running it").
  The exact mode must stay identical; do not loosen a comparison.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request
  (the `susie_*` cases are not run in CI: run them once with `SUSIE_FAST` set), and with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* **Speed-ups that keep the result** go into both modes. Check them against the plain path
  (`COLOC_FAST_PLAIN=1 coloc_fast batch ...` must write the same file).
* **A correction or a change that leaves coloc's path of operations** goes into the default
  mode only, as a named switch that `--exact` turns off, with its count in
  `docs/VALIDATION.md` ("The two modes compared") and its paragraph in
  `docs/COLOC_NOTES.md` and in the README's folded section. Every error written down in
  `docs/COLOC_NOTES.md`, corrected or not, gets its **Upstream:** line there (report it to
  coloc's maintainers or not, and why), by the rule of the `port-tool` skill, step 7; no
  agent files a report on its own.
* **Never call `f64::exp`, `ln`, `powf` or another function of the system's maths library in
  code that produces results.** Use fast_core's (`fast_libm::Glibc`, `fast_rlib`,
  `fast_rstats`); a function that is missing there is added there.
* **No code that only one architecture can run** without a portable path beside it. The only
  code of its own that depends on the platform is `src/pread.rs`. Check the other targets
  before pushing: `cargo check --release --tests --target aarch64-apple-darwin` (and
  `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), after `rustup target add`. That is
  weaker than running the tests there, and it is all that is available: no workflow runs on
  those platforms.
* **Adding a bundled case:** add it to `validation/golden/make_golden.R`, rebuild the key in
  the container, run `python3 validation/golden/check_inputs.py tests/golden`, commit both.
  Only synthetic or public data.
* **CI minutes:** no budget; count them at a release with `ci_minutes.sh` of the port-tool
  skill and report the number. `ci.yml` runs on Linux x86-64 once per pull request and on
  main. `release.yml` builds and tests the Linux x86-64 binary and the Apptainer image when a
  new version reaches main; started by hand (`gh workflow run release.yml --ref <branch>`) it
  does the same and publishes nothing: do that once when `container/coloc_fast.def`,
  `container/Dockerfile` or the build changes. No workflow here runs on macOS, Windows or
  Linux arm64 (fast-genetics/skills, issue 26). Both files are the templates of the port-tool
  skill.
* **Releasing.** A release is made by merging a pull request: raise `version` in
  `Cargo.toml` (and in the `coloc_fast` entry of `Cargo.lock`) and write
  `docs/releases/vX.Y.Z.md` (what changed, and any result that changes) in it. A new version
  without its notes fails the pull request. When it is merged, `release.yml` builds and tests
  the Linux x86-64 binary, builds the Apptainer image from `container/coloc_fast.def` and
  runs `selftest` in it, tags the merge commit `vX.Y.Z`, publishes the release with the notes,
  the binary, the image and their checksums, and pushes the Docker image
  `ghcr.io/fast-genetics/coloc_fast`. Nobody makes a tag or an image by hand. No binary is
  released for the other platforms.
* **susie_fast in the images.** Both images hold the Linux x86-64 binary of a susie_fast
  release, its checksum verified against the release's `.sha256` file. The version is
  `SUSIE_FAST_VERSION` in `release.yml`; the default of `ARG SUSIE_FAST_VERSION` in
  `container/Dockerfile` must be the same. The bundled `susie_*` cases are not run in CI.
* Contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
