# Notes on coloc 5.2.3

What was learned about the original while porting it: its errors, and its behaviour that looks
odd and is reproduced. Everything here refers to the source of coloc 5.2.3 as on CRAN
(`coloc_5.2.3.tar.gz`, SHA-256 `259dbd9613d809aa60ad148f6e187249642510f0dbbd15a50b25588d9a426150`),
run in R 4.3.3. `--exact` reproduces all of it.

## What is reported to coloc's maintainers

Each error below has a line **Upstream:** that says whether it is reported as an issue in
coloc's repository, by the organisation's rule (`port-tool`, step 7, "Reporting an error to
the original"): an error is reported when it gives a wrong number or selection without a stop
or a telling warning on input reachable through documented options, or when a documented
feature cannot run at all.

Checked on 14 December 2026: the head of coloc's default branch is commit `27776b1`
(16 October 2026), version 6.0.3; the release on CRAN is 5.2.3 (3 October 2023). Nothing
here is marked `report`: the one error that would meet the rule is reported already.

## Errors

### 1. `sensitivity()`: the grid of p12 ends at `min(p1, p1)`, and can stop the function

**Upstream:** not reported: already reported by others:
<https://github.com/chr1swallace/coloc/issues/53> (the stop, open since 2021) and
<https://github.com/chr1swallace/coloc/pull/80> (`min(p1, p2)`, open since 2022, not merged).
The line is unchanged on the default branch (`R/sensitivity.R` line 133 at `27776b1`).

`R/sensitivity.R`:

```r
testp12 <- 10^seq(log10(p1*p2),log10(min(p1,p1)),length.out=npoints)
testH <- prior.snp2hyp(pp["nsnps"],p12=testp12,p1=p1,p2=p2)
testpp <- as.data.frame(prior.adjust(summ=pp,newp12=testp12,p1=p1,p2=p2,p12=p12))
```

Two things go wrong.

* `min(p1, p1)` is `p1`. The largest prior that makes sense for a shared variant is the
  smaller of the two, `min(p1, p2)`; when `p2 < p1` the grid runs past it.
* The first value of the grid is `10^log10(p1*p2)`, which is not always `p1*p2`: the two
  roundings can leave it one unit in the last place below. `prior.snp2hyp()` returns `NULL`
  when any `p12 < p1*p2`, and `prior.adjust()` then stops with `non-numeric matrix extent`.
  The same happens when the grid runs past `p2`.

In the bundled answer key 4 of 16 calls of `sensitivity()` with a rule stop this way (all
with `p1 = 1e-3, p2 = 1e-5`). Example on the bundled data:

```bash
coloc_fast abf --d1 tests/golden/sens_shared/d1.tsv --d2 tests/golden/sens_shared/d2.tsv \
  --type1 quant --type2 quant --sdy1 1 --sdy2 1 --p1 1e-3 --p2 1e-5 --p12 1e-6 --out pair
coloc_fast sensitivity --summary pair.summary.tsv --rule 'H4 > 0.5' --exact   # Error: non-numeric matrix extent
coloc_fast sensitivity --summary pair.summary.tsv --rule 'H4 > 0.5'           # a hundred rows
```

**Default mode:** the grid runs from `p1*p2` to `min(p1, p2)`, and its two ends are those
numbers themselves. Switch in the code: `as_original` of `sens::sensitivity`.

### 2. A prior per variant does not give five probabilities

**Upstream:** not reported: not a documented use. The help page of `coloc.bf_bf()` describes
each prior as one probability; a vector is outside the documented options.

`coloc.bf_bf()` accepts vectors for `p1`, `p2` and `p12`, but `combine.abf()`, which it
calls, is written for single numbers: `log(p1) + logsum(l1)` becomes a vector, and the
result has one "probability" per variant and hypothesis (columns `PP.H5.abf`, `PP.H6.abf`
and so on), with a warning that the data length is not a multiple of the number of columns.
There is no defined result to reproduce. coloc_fast takes single numbers for the priors, in
both modes; the nine calls of the bundled key with vector priors are listed as not ported.

### 3. `finemap.bf()`: a removal of duplicates that never runs, and a variable that does not exist

**Upstream:** not reported: the first changes no result, and the second is a stop on input
without a single finite Bayes factor.

```r
hits=results$hit1
if(any(duplicated(hits))) {
```

The column is called `hit`, so `hits` is `NULL` and the branch is never taken. And when all
posteriors of a row are missing, the function assigns to `pp.abf`, which does not exist in
it, and stops with `object 'pp.abf' not found`. Both are reproduced in both modes: the
first changes nothing, the second is a stop on input without any finite Bayes factor.

### 4. `runsusie()`: a fit that does not converge is repeated without an end

**Upstream:** not reported: behaviour the original documents (`repeat_until_convergence`,
default `TRUE`: "keep running until susie_rss() indicates convergence").

`R/susie.R`:

```r
while(!converged) {
  res=do.call(susie_rss, c(list(z=z, R=LD, max_iter=maxit), susie_args))
  converged=res$converged
  ...
  if(!converged)
    maxit=maxit * 100 # no point in half measures!
}
```

The fit starts again from the beginning with 100, 10,000, 1,000,000 iterations and so on.
SuSiE does not always converge: with summary statistics of a very large study and LD from a
reference panel it can go round in a cycle. The call then does not return. On public data
(GWAS of more than a million people, LD from 1000 Genomes) this happened in a large share of
the pairs tried ([VALIDATION.md](VALIDATION.md)). coloc_fast does the same in both modes,
as the fits are the original's; what it gains is that each round is much shorter.
`--max-iter N --no-repeat` is `maxit = N, repeat_until_convergence = FALSE`: one fit, and a
stop with an error if it has not converged.

## Odd, intended or harmless, and reproduced in both modes

* **The last column is the null.** `logbf_to_pp()` is called with `last_is_null = TRUE` on
  matrices that may have no column `null` (the matrices `coloc.susie()` passes on have
  none). The last variant is then treated as the null hypothesis when the share of the
  posterior on the common variants is computed (the trimming by `overlap.min`). The five
  probabilities are not affected, only which pairs of credible sets are kept.
* **The order of the rows, and with it the last digits, follows the session.**
  `coloc.abf()` joins its two tables with `merge()`, which sorts the result by variant name
  in the collation of the R session: with ICU (any UTF-8 locale) letters sort without regard
  to case and punctuation before digits, in the C locale by byte. The sums over variants are
  taken in that order. The pinned original runs in a UTF-8 locale, and `--exact` gives that
  order for names of ASCII characters; for other names it stops and says so. The default
  mode keeps the rows in the order of the first dataset, which needs no such rule. Over the
  72,825 pairs of the public campaign the order of the rows did not change one bit of a
  posterior probability, because R adds in extended precision.
* **Numbers read by `fread`.** `data.table::fread` does not always return the double nearest
  to the decimal text (about one number in a few thousand is one unit in the last place
  off). A pipeline that reads its tables with `fread` computes on those numbers, and
  `--exact` reads them the same way; the default mode reads the nearest double. In the
  public campaign this changed a posterior probability in 66 of 72,825 pairs, by at most
  3e-15.
* **The priors are adjusted in very large regions.** When `p1 * nsnps >= 1` the prior is set
  to `1/(nsnps + 1)`, with a warning; `nsnps` is the number of variants of each dataset
  before the join for `p1` and `p2`, and of the joined table for `p12`.
* **`sdY` is estimated with a warning.** For a quantitative trait without `sdY`, it is
  estimated from MAF and N by a regression through the origin, with the warning
  `estimating sdY from maf and varbeta, please directly supply sdY if known` at every call.
* **A p-value stored as 0.** A large study stores a p-value below the smallest double as 0.
  coloc takes z from `pvalues` only for a dataset without `beta` and `varbeta`, and stops
  there on the first p-value of 0 (`pvalues should not be negative or exactly 0`): the
  strongest variants are never lost or tied without a word. With `beta` and `varbeta` the
  column `pvalues` is not read at all, not for the Bayes factors and not for the warning
  below, whose p-values come from `beta` and `varbeta`. `batch` reads the effects and
  standard errors of its tables and no p-value. So no quantity comes from a stored p-value
  where the effect and its standard error are given, in both modes, and nothing was changed
  (the test `a_stored_p_value_of_0_changes_nothing_when_the_effects_are_given`). A table
  that has only p-values, some of them 0, cannot be used as it is: give effects and
  variances.
* **The smallest p-value.** `check_dataset()` warns when the smallest p-value of a dataset
  is above 1e-6, and prints it with five significant digits.

## What went to the shared library

Three things that coloc's results rest on are R's and the C library's, not coloc's, and
were written for this port: the order R gives to names (which decides the order of
`merge()`), numbers as text (`as.character()`, `format()`), and glibc's `log10`. They are in
`fast_core` 0.3.0 (`fast_rstats::text`, `fast_libm::log10`), each with its answer key. One
thing was noticed there and not changed: `lm()` of `fast_rstats` looks for every row among
the rows it keeps, which costs 5 ms for 7,000 rows; `lm_one_pass()` gives the same bits in
0.1 ms and is what coloc_fast calls.
