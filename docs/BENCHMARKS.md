# Benchmarks: coloc 5.2.3 in R against coloc_fast

Every number here was measured on public data and can be repeated with the scripts of
`validation/public/` and `validation/bench/`. The tables are made by
`validation/bench/collect_runs.py` from the files in [`docs/results/bench/`](results/bench).

## How it was measured

* **What.** For every run: CPU time (user plus system, of the process and of everything it
  starts), wall time and peak memory, taken with `/usr/bin/time` through
  `validation/sampled.py`, which also samples the run while it goes. One thread unless
  stated.
* **CPU time is what is compared.** Ratios and charts are in CPU time; wall time and peak
  memory stand beside it. The tables sit on a network share, so wall time includes waiting
  for it: the first run of coloc_fast on the campaign took 177 s of wall time for 102 s of
  CPU time, the next one 96 s for 96 s.
* **Two comparisons, and they give different answers.**
  *A whole run*: from the tabix-indexed tables to the posterior probabilities of every
  pair. coloc has no reader, so the original here is a pipeline in R as people write it:
  `tabix`, `data.table::fread`, and `coloc.abf()` for every gene
  ([`stock_pipeline.R`](../validation/public/stock_pipeline.R)), against one
  `coloc_fast batch` command. *One call*: `coloc.abf()` on two datasets already in an R
  session, against `coloc_fast abf` on two files. coloc_fast wins the first by 10 to 25
  times and does not win the second.
* **The original.** coloc 5.2.3 in R 4.3.3 with data.table, in the container of
  `container/original/`; one R session per run.
* **coloc_fast.** Commit `373dd5e`, exact mode (`--exact`) and default
  mode.
* **Machine.** A virtual machine with 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz) and
  15.6 GB of memory, Linux 5.15.
* **Where the data were.** The GWAS and eQTL tables on a network share (CIFS).
* **Runs at once.** The campaign with the original was split over three R sessions that ran
  side by side, with the fourth core free; its CPU time is their sum and its wall time the
  longest of the three. The MHC, 100-locus and 10-locus runs of the original also ran three
  at a time. Every run of coloc_fast ran alone.
* **Same result.** In every timed run coloc_fast `--exact` gave the pairs of the original,
  every one identical (`validation/public/compare.py`).

## When the gain is worth having

* **For a whole run, always.** From one locus (2.8 CPU seconds against 0.11) to 800 (27
  minutes against 1.7), coloc_fast needs 15 to 25 times less CPU time, and 10 to 16 times
  less memory (0.13 GB against 1.4 GB on the campaign). On four threads the campaign takes
  30 seconds.
* **Less in the MHC** (10 times): there a gene has thousands of variants, and both programs
  spend most of their time reading them.
* **Where the time of coloc_fast goes.** About two thirds is reading: decompressing the
  windows of the tables (about 1 GB per second) and parsing their lines. The colocalisation
  itself takes about 0.3 ms per pair. coloc_fast reads a window about as fast as the `tabix`
  program alone does.
* **For one call, coloc is as good.** `coloc.abf()` on 1,000 variants takes R 5 ms; a
  program that has to start and read two files cannot beat that, and called from R it is
  slower (text in, text out). Use coloc for a pair, or for a few hundred pairs already in
  memory; use `coloc_fast batch` when the pairs are in tables.
* **Not measured:** `coloc.bf_bf` at scale. For colocalisation of precomputed Bayes factors
  of millions of pairs, [gpu-coloc](https://github.com/mjesse-github/gpu-coloc) exists and
  is built for that; coloc_fast's `bf` command is one call at a time.

## Totals

| Run | Pairs | R pipeline, CPU s | coloc_fast `--exact`, CPU s | ratio | coloc_fast default, CPU s | ratio | R wall s | coloc_fast wall s | R peak GB | coloc_fast peak GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Public campaign, 800 loci | 72,825 | 1,617 | 102 | 15.8 | 95.8 | 16.9 | 612 | 177 | 1.43 | 0.13 |
| The MHC, 24 windows of 500 kb | 5,570 | 171 | 17.1 | 10.0 | 16.6 | 10.3 | 178 | 17.6 | 1.10 | 0.11 |
| 100 loci | 7,306 | 148 | 9.51 | 15.6 | 8.73 | 17.0 | 168 | 19.4 | 0.63 | 0.04 |
| 10 loci | 1,168 | 26.5 | 1.61 | 16.5 | 1.51 | 17.6 | 29.6 | 3.2 | 0.46 | 0.04 |
| 1 locus | 39 | 2.78 | 0.11 | 25.3 | 0.11 | 25.3 | 3.28 | 0.44 | 0.28 | 0.02 |

The campaign on four threads: coloc_fast `--exact` 100 CPU s in 30.1 s of wall time, peak 0.21 GB; default mode 96.6 CPU s in 29.7 s. The output is the same file as on one thread.

## `coloc.susie`

182 pairs of a GWAS locus and a gene from public data, each with its LD matrix as a text
table (266 to 975 variants; [VALIDATION.md](VALIDATION.md) says how they were chosen). R: one
session reads the three files of each pair with `fread` and calls `coloc.susie`; the 182
pairs were split over three sessions running side by side. coloc_fast: one start of
`coloc_fast susie` per pair, which starts susie_fast for each fit, one pair at a time, nothing
else running. Same machine and storage as above; CPU time is user plus system time of
everything started, sampled over the run ([`susie_usage.tsv.gz`](results/bench/susie_usage.tsv.gz)).

| Run | Pairs | R, CPU s | `coloc_fast susie --exact`, CPU s | ratio | default, CPU s | R wall s (three sessions) | coloc_fast wall s | R peak GB | coloc_fast peak GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `coloc.susie`, public pairs | 182 | 357 | 41.2 | 8.7 | 42.3 | 271 | 111 | 0.45 | 0.07 |

The results are identical in all 182 pairs. The wall time of coloc_fast is well above its
CPU time because the inputs are 182 text tables of up to a million numbers on a network
share. Pairs in which a SuSiE fit does not converge within 10,000 iterations are not in
this table: the original does not finish them in reasonable time (see VALIDATION.md).

## One call, by number of variants

| Variants | `coloc.abf()` in R, CPU s | `coloc_fast abf` (two files), CPU s | coloc_fast from R, CPU s | same five numbers |
|---:|---:|---:|---:|---|
| 100 | 0.003 | 0.002 | 0.005 | yes |
| 1,000 | 0.005 | 0.005 | 0.016 | yes |
| 10,000 | 0.035 | 0.042 | 0.164 | yes |
| 100,000 | 0.564 | 0.408 | 2.07 | yes |
| 1,000,000 | 7.54 | 4.65 | 30.9 | yes |

## Use of the machine over the course of the runs

Every run was sampled while it ran (seconds since the start, CPU seconds so far, memory in use, threads): `docs/results/bench/usage.tsv.gz`, one row per sample and a last row per run with the totals. A run of the original is an R session inside its container; its numbers include the tabix processes it starts.

| Program | Runs | Wall time, hours | CPU time, hours | Cores in use (CPU / wall) | Largest peak, GB |
|---|---:|---:|---:|---:|---:|
| R pipeline with coloc 5.2.3 | 7 | 0.583 | 0.546 | 0.94 | 1.43 |
| coloc_fast --exact | 5 | 0.060 | 0.036 | 0.60 | 0.13 |
| coloc_fast | 5 | 0.035 | 0.034 | 0.98 | 0.13 |
