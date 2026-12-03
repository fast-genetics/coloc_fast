# Third-party work this program is built on

coloc_fast is distributed under the GNU General Public License, version 3 or later (see
`LICENSE`). Parts of it follow the code of other projects closely. Their notices are below.

## coloc

`src/abf.rs`, `src/bf.rs` and `src/sens.rs` reimplement, operation for operation, functions
of the R package coloc, version 5.2.3 (https://github.com/chr1swallace/coloc): `R/claudia.R`
(`coloc.abf`, `finemap.abf`, `process.dataset`, `combine.abf`, `sdY.est` and their helpers),
`R/check.R` (`check_dataset`), `R/susie.R` (`coloc.bf_bf`, `finemap.bf`, `logbf_to_pp`) and
`R/sensitivity.R` (`sensitivity`, `prior.adjust`, `prior.snp2hyp`). The messages of errors
and warnings are coloc's.

    coloc: Colocalisation Tests of Two Genetic Traits
    Authors: Chris Wallace, Claudia Giambartolomei, Vincent Plagnol
    Licence: GPL (version 2 or 3)

## susieR

`coloc.susie()` fits each trait with `susie_rss()` of susieR 0.14.2
(https://github.com/stephenslab/susieR, BSD 3-clause). coloc_fast does not contain that fit:
it runs the susie_fast program for it (https://github.com/fast-genetics/susie_fast,
GPL-3.0-or-later), which carries susieR's notice. The Apptainer image of a release holds the
binary of a susie_fast release beside coloc_fast.

## fast_core, susie_fast

What coloc's results rest on in R and in the C library comes from fast_core: the long-double
sums, `exp`, `log`, `log10`, `pow`, R's normal distribution functions, `lm`, the order R gives
to names and the rows of `merge()`, numbers as text, and the answer-key harness
(https://github.com/fast-genetics/fast_core, GPL-3.0-or-later, version 0.3.0), which lists
its own sources (R, glibc, the reference BLAS). `src/tabix.rs`, `src/pread.rs` and
`src/fread.rs` were taken from susie_fast (https://github.com/fast-genetics/susie_fast,
GPL-3.0-or-later). `validation/golden/lib.R`, `parse_exact.py` and `check_inputs.py` were
taken from mr_fast (https://github.com/fast-genetics/mr_fast, GPL-3.0-only for the tool; these
helper scripts are used here with the same authorship).

## Rust crates

zune-inflate (MIT, Apache-2.0 or Zlib), flate2 (MIT or Apache-2.0), memchr (MIT or
Unlicense), rayon (MIT or Apache-2.0), md-5 (MIT or Apache-2.0).
