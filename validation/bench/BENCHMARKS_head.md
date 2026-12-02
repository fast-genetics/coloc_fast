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

