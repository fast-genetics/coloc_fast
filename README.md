<h1 align="center">coloc_fast</h1>

<p align="center"><b>Colocalisation of two traits from summary statistics, for many pairs at once.<br>The numbers of the R package <code>coloc</code>, bit for bit, at 16× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/coloc_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/coloc_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20x86--64%20binary%20%7C%20others%20from%20source-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-72%2C825%20pairs%20identical-1baf7a"></a>
</p>

| 16× | 0 of 72,825 | 1 file |
|:---:|:---:|:---:|
| less CPU time for a whole run, from the tables to the posteriors | pairs differ from coloc 5.2.3 | no dependencies; a Linux x86-64 binary, other systems from source |

coloc_fast is a rewrite in Rust of the colocalisation tests of coloc (`coloc.abf`,
`coloc.bf_bf` and what goes with them), together with the work around them: reading the
GWAS and QTL tables, matching their variants, and running every gene against every locus.
It does not change the method. It repeats coloc's arithmetic step for step, so the output
is the same.

For one pair, or a few hundred already in an R session, use coloc: a single call takes
milliseconds and coloc_fast is not faster there. This tool is for the pairs that sit in
tables, in their thousands and millions.

It covers `coloc.abf()`, `finemap.abf()`, `coloc.bf_bf()`, `coloc.susie()` and the numbers of `sensitivity()`, not all of coloc: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="CPU time of a pipeline in R with coloc 5.2.3 against coloc_fast: 800 GWAS loci against three tissues, 72,825 pairs, 27 minutes against 102 seconds; the MHC in 24 windows, 5,570 pairs, 171 seconds against 17" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Each pair of bars is a whole run in CPU time (user plus system), one thread: every gene of three GTEx tissues against each GWAS locus, from the tabix-indexed tables to the five posterior probabilities. coloc has no reader, so the grey bar is a pipeline as people write it in R (<code>tabix</code>, <code>data.table::fread</code>, then <code>coloc.abf()</code> per gene) and the blue bar one <code>coloc_fast batch</code> command. <b>Public campaign</b>: 800 loci of four GWAS. <b>The MHC</b>: chromosome 6 from 28 to 34 Mb in 24 windows, two GWAS. Public data, one 4-core machine; wall time and memory are in <a href="docs/BENCHMARKS.md">docs/BENCHMARKS.md</a>.</sub>

## Install

```bash
curl -L -o coloc_fast https://github.com/fast-genetics/coloc_fast/releases/latest/download/coloc_fast-x86_64-linux
chmod +x coloc_fast && ./coloc_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform, where results are identical to coloc 5.2.3 in R. On other systems build it from
source, which needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/coloc_fast && cd coloc_fast
cargo build --release && target/release/coloc_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | identical to the reference |
| macOS on Apple silicon | identical to the reference |
| Windows, x86-64 | identical to the reference |

`selftest` checks the build on your machine: it runs nine bundled calls and the order of
6,107 names and compares every bit with what R returned. coloc_fast has no tolerance on any
platform, so identity is the only check it makes. "Identical" is the bundled key and
`selftest`, last run on a machine of each kind for version 0.1.1. No binary is released for
these three systems and no workflow runs on them any more, so later versions are not tested
there; [docs/VALIDATION.md](docs/VALIDATION.md#platforms) says what else is known. Containers:
`docker run ghcr.io/fast-genetics/coloc_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/coloc_fast:latest`), or the Apptainer image
of the release, `coloc_fast-X.Y.Z-x86_64.sif`.

The `susie` command (`coloc.susie()`) also needs the
[susie_fast](https://github.com/fast-genetics/susie_fast) program, 2.2.0 or newer, which makes
the SuSiE fits (its releases hold a binary for Linux x86-64): put it on the PATH or name it
with `--susie-fast`. The Apptainer image of the release includes it, and the Docker image
from version 0.1.2 on.

## Quick start

```bash
coloc_fast batch --loci loci.tsv --datasets datasets.tsv --out pairs.tsv --threads 8
```

`loci.tsv` lists the GWAS loci (`region_id chr start end sumstats`, the table in the
harmonised format of the GWAS Catalog), `datasets.tsv` the QTL tables (`tissue path`, in the
format of the eQTL Catalogue); all tables bgzip-compressed with a tabix index. Every gene
with statistics in a locus gets one row in `pairs.tsv`: the number of common variants and
the posterior probabilities of H0 to H4. One pair from two tables is
`coloc_fast abf --d1 a.tsv --d2 b.tsv --type1 cc --type2 quant --n2 600`; a runnable example
is in [`examples/`](examples).

By default coloc_fast runs with the corrections listed under
[Errors of coloc that are fixed here](#errors-that-are-fixed). `--exact` gives coloc's
results exactly, errors included, for reproducing an existing analysis.

## Is it really the same?

| What was compared with coloc 5.2.3 in R 4.3.3 | How much | Different |
|---|---:|---:|
| Everything `coloc.abf`, `finemap.abf`, `coloc.bf_bf`, `finemap.bf`, `check_dataset` and `sensitivity` return, warnings and errors included, on synthetic data | 484 calls | **0** |
| `coloc.susie`, with the two SuSiE fits made by susie_fast | 41 calls | **0** |
| `coloc.susie` on public data with LD from 1000 Genomes | 182 pairs | **0** |
| 800 GWAS loci of four studies against every gene of three GTEx tissues: the summary of `coloc.abf` | 72,825 pairs | **0** |
| The same pairs: the whole per-variant table (by its MD5) and every warning | 72,825 pairs | **0** |
| The MHC in 24 windows | 5,570 pairs | **0** |
| The plain path without shortcuts, and four threads, against the fast path on one | 72,825 pairs | **0** |

This is the exact mode on Linux x86-64, the reference platform, where "the same" means every
bit of every number. coloc_fast takes nothing from the machine: the long-double sums, `exp`,
`log` and the order of names come with it (from fast_core), and the other platforms gave the
same bits where they were tried: the bundled key (484 of its 525 calls; the 41 of
`coloc.susie` need susie_fast) and `selftest` were run natively on Linux arm64, macOS on
Apple silicon and Windows x86-64 for versions 0.1.0 and 0.1.1. Later versions are not run
there. Every row can be reproduced from public or synthetic data:
[docs/VALIDATION.md](docs/VALIDATION.md).

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of coloc that are fixed here</b></summary>

**`sensitivity()` can stop on its own grid.** The values of `p12` it tries run from
`10^log10(p1*p2)` to `min(p1, p1)`. The first can fall one unit in the last place below
`p1*p2`, and the last lies above `p2` when `p2 < p1`; in both cases coloc stops with
`non-numeric matrix extent`. By default the grid runs from `p1*p2` to `min(p1, p2)`, and its
ends are those numbers themselves. In the bundled answer key 4 of 16 calls stop in coloc
and run here.

Two changes of the default mode are not corrections of coloc but leave its path of
operations:

* **Numbers are read as the nearest double.** A pipeline in R reads its tables with
  `fread`, which is one unit in the last place off for about one number in a few thousand.
  This changed a posterior probability in 66 of 72,825 pairs, by at most 3e-15.
* **The joined variants stay in the order of the first table.** coloc sorts them by name in
  the collation of the R session. This changed no posterior probability in 72,825 pairs,
  and it lifts the need for names of ASCII characters.

`--exact` turns all of this off. Not ported in either mode: a prior per variant, which in
coloc 5.2.3 does not give five probabilities. Long form: [docs/COLOC_NOTES.md](docs/COLOC_NOTES.md).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Function of coloc | Input |
|---|---|---|
| `batch` | `coloc.abf()` for every gene of every QTL dataset in every GWAS locus | `--loci`, `--datasets`, `--out`; `--threads`, `--min-common`, `--first`, `--last`, `--p1`, `--p2`, `--p12`, `--digest` |
| `abf` | `coloc.abf()` | `--d1`, `--d2` (tables with `snp` and `beta`, `varbeta` or `pvalues`, `MAF`; optionally `position`, `N`), `--type1`, `--type2`, `--n1`, `--s1`, `--sdy1` and the same with 2, the priors, `--out` |
| `finemap` | `finemap.abf()` | `--d`, `--type`, `--n`, `--s`, `--sdy`, `--p1`, `--out` |
| `susie` | `coloc.susie()`: a SuSiE fit of each trait, then every pair of their credible sets | `--d1`, `--d2`, `--ld` (the LD matrix as a table; `--ld2`), types and N as for `abf`, the priors, `--overlap-min`, `--no-trim`, `--seed`, `--susie-fast`, `--susie-args`, `--out`. Needs the [susie_fast](https://github.com/fast-genetics/susie_fast) program for the fits |
| `bf` | `coloc.bf_bf()`, the step of `coloc.susie()` after the two SuSiE fits, for fits that exist already | `--bf1`, `--bf2` (log Bayes factors, one row per credible set), the priors, `--overlap-min`, `--no-trim`, `--out` |
| `finemap-bf` | `finemap.bf()` | `--bf`, `--p1`, `--out` |
| `sensitivity` | the numbers of `sensitivity()` | `--summary` (written by `abf`), `--rule`, `--npoints`, `--out` |
| `selftest` | | |

`--exact` on any of them. Not available: `coloc.signals()` and `finemap.signals()`, the
plots, a prior per variant, other column names in `batch`. From R:
[`r/coloc_fast.R`](r/coloc_fast.R). Everything in detail: [AGENTS.md](AGENTS.md).

</details>

<details>
<summary><b>How it was validated</b></summary>

The original is coloc 5.2.3 in R 4.3.3 with the reference BLAS, pinned in a container
([`container/original/`](container/original)). Its output on 525 calls with synthetic data
is stored in the repository with every bit of every number (`tests/golden`), 60 of them calls
that stop with an error; `cargo test` compares all of it without R. On public data, a
pipeline in R ran `coloc.abf` for 72,825 pairs of a GWAS locus and a gene (four GWAS, three
GTEx tissues, windows of 200 kb to 1 Mb), and `coloc_fast batch --exact` gave the same
summary, the same warnings and the same per-variant table for every pair. Behaviour of
coloc that looks odd and is reproduced: the order of the rows follows the collation of the
R session; the last column of a matrix of Bayes factors is taken as the null even when it
is a variant; `sdY` is estimated with a warning at every call. To repeat it:
[docs/VALIDATION.md](docs/VALIDATION.md#running-it).

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

All times are CPU seconds on one thread; wall time and every run are in
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_loci_time-dark.svg">
  <img alt="CPU time of a whole run by number of GWAS loci, 1 to 800: the R pipeline 2.8 to 1,617 seconds, coloc_fast 0.11 to 102 seconds" src="docs/img/bench_loci_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_loci_memory-dark.svg">
  <img alt="Peak memory of a whole run by number of GWAS loci: the R pipeline 0.28 to 1.43 GB, coloc_fast 0.02 to 0.13 GB" src="docs/img/bench_loci_memory-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_call_time-dark.svg">
  <img alt="CPU time of one colocalisation by number of variants, 100 to a million: coloc.abf in R 0.003 to 7.5 seconds, the coloc_fast program 0.002 to 4.7 seconds, coloc_fast called from R 0.005 to 31 seconds" src="docs/img/bench_call_time-light.svg" width="760">
</picture>

| Run | Pairs | R pipeline | coloc_fast | Memory |
|---|---:|---:|---:|---|
| 1 locus | 39 | 2.8 s | 0.11 s | 0.28 GB against 0.02 |
| 100 loci | 7,306 | 148 s | 9.5 s | 0.63 GB against 0.04 |
| 800 loci | 72,825 | 1,617 s | 102 s | 1.43 GB against 0.13 |
| The MHC, 24 windows | 5,570 | 171 s | 17 s | 1.10 GB against 0.11 |
| 800 loci, four threads | 72,825 | - | 100 s of CPU, 30 s of wall time | 0.21 GB |

**Where coloc is good enough.** One call of `coloc.abf()` on 1,000 variants takes R 5 ms,
and the third chart shows that coloc_fast does not beat it for a single call (called from R
it is slower). The gain is in whole runs, 10 to 25 times, because the R pipeline spends its
time around the calls: reading, subsetting and joining tables, and building data frames.

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* The tables are read once per locus, straight from the compressed blocks, and only the
  columns that are used are parsed.
* A variant is a number, not a name: names are looked up once per locus, and the join of a
  gene with the GWAS is a lookup in an array.
* The GWAS side of a locus is checked and turned into Bayes factors once, not once per gene.
* R's order of the joined rows is found by one sort per locus instead of one per gene.
* The p-values that coloc computes only to decide a warning are skipped when the warning
  cannot arise.
* The sums are R's long-double sums, the functions are those of the reference platform's
  maths library, and both are compared bit by bit with the plain path on every pair.

</details>

<details>
<summary><b>Limitations</b></summary>

* In scope is colocalisation from summary statistics from start to end: reading the tables,
  matching the variants, `coloc.abf` with both forms of input and both trait types,
  `finemap.abf`, `coloc.susie` (the fits by susie_fast) and the colocalisation of credible
  sets from their Bayes factors (`coloc.bf_bf`, `finemap.bf`), and the numbers of
  `sensitivity`.
* Out of scope, with the reason: the plots (presentation); `coloc.signals` and
  `finemap.signals` (the conditioning method that `coloc.susie` replaced, with an answer key
  of its own to build); `findends`, `findpeaks` and the simulation helpers (not
  run at scale); a prior per variant (no defined result in coloc 5.2.3). Each can be
  proposed as an addition.
* `batch` reads GWAS tables in the harmonised format of the GWAS Catalog and QTL tables in
  the format of the eQTL Catalogue, both bgzip-compressed and tabix-indexed, and matches
  variants by position and the two alleles.
* In exact mode variant names must be ASCII (R's order of other names is not ported).
* `susie` takes one pair per call and its LD matrix as a text table; `back_calculate_lbf` and
  `coloc.susie_bf` are not ported. As in coloc, a SuSiE fit that has not converged is run
  again with 100 times the iterations, without an end: with a very large GWAS and LD from a
  reference panel that happened in 58 of 240 public pairs. `--max-iter N --no-repeat` stops
  with an error instead. Of susieR's warnings only the one about convergence is passed on.
* Memory: the rows of one window of each table; 0.13 GB on the campaign with one thread, 0.21 GB with four.

</details>

## Upstream and licence

| | |
|---|---|
| Original | [coloc](https://github.com/chr1swallace/coloc) 5.2.3, by Chris Wallace, Claudia Giambartolomei and Vincent Plagnol |
| Licence of the original | GPL (version 2 or 3) |
| What was ported | `src/abf.rs`, `src/bf.rs` and `src/sens.rs` follow coloc's `R/claudia.R`, `R/check.R`, `R/susie.R` and `R/sensitivity.R`, operation for operation. Nothing was written from the papers alone |
| Other code followed | [fast_core](https://github.com/fast-genetics/fast_core) 0.3.0 for everything of R and of the C library that the results rest on (long-double sums, `lm`, the normal distribution, the maths functions, the order of names and `merge()`, numbers as text); susie_fast for the SuSiE fits of `coloc.susie` and for the table reader (notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of coloc_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): every timing, with CPU time, wall time and peak memory
- [docs/COLOC_NOTES.md](docs/COLOC_NOTES.md): the errors of coloc, and what else was learned about it
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

coloc is the work of Claudia Giambartolomei, Chris Wallace and colleagues. Please cite their
papers:

* Giambartolomei C, Vukcevic D, Schadt EE, et al. (2014). [Bayesian test for colocalisation
  between pairs of genetic association studies using summary statistics](https://doi.org/10.1371/journal.pgen.1004383).
  *PLoS Genetics* 10:e1004383.
* Wallace C (2020). [Eliciting priors and relaxing the single causal variant assumption in
  colocalisation analyses](https://doi.org/10.1371/journal.pgen.1008720). *PLoS Genetics*
  16:e1008720.
* Wallace C (2021). [A more accurate method for colocalisation analysis allowing for multiple
  causal variants](https://doi.org/10.1371/journal.pgen.1009440). *PLoS Genetics* 17:e1009440.
  For `coloc.susie()`, with the SuSiE papers (listed in
  [susie_fast](https://github.com/fast-genetics/susie_fast#how-to-cite)).

In your methods, also say that you used coloc_fast, which version, and whether you ran it
with `--exact`. A sentence to copy; change the version to the one you ran
(`coloc_fast --version`).

**With `--exact`:**

> Colocalisation analysis was performed with coloc ([Giambartolomei et al., 2014](https://doi.org/10.1371/journal.pgen.1004383); [Wallace, 2020](https://doi.org/10.1371/journal.pgen.1008720)) using coloc_fast v0.1.2, a reimplementation of coloc 5.2.3 that, run with `--exact` as here, reproduces its results exactly.

**Without `--exact` (the default mode):**

> Colocalisation analysis was performed with coloc ([Giambartolomei et al., 2014](https://doi.org/10.1371/journal.pgen.1004383); [Wallace, 2020](https://doi.org/10.1371/journal.pgen.1008720)) using coloc_fast v0.1.2, a reimplementation of coloc 5.2.3 that, in the default mode used here, gives the results of coloc apart from three documented changes: numbers are read as the nearest double, the joined variants keep the order of the first table, and the grid of `sensitivity()` is corrected.
