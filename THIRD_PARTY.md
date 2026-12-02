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

## R

`src/rtext.rs` reproduces what R 4.3.3 (https://www.r-project.org, GPL-2 or later) does with
text on the way to a result of coloc: the order of `order()` for character vectors, which
`merge()` uses, and `as.character()` and `format()` of numbers. The order itself is that of
the Unicode collation (CLDR root) that R takes from the ICU library; its table for the
ASCII characters was read from R's own output (`tests/golden/collate`).

## The GNU C Library (glibc)

`log10` in `src/sens.rs` follows glibc 2.39, `sysdeps/ieee754/dbl-64/e_log10.c`:

    Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
    Developed at SunPro, a Sun Microsystems, Inc. business.
    Permission to use, copy, modify, and distribute this software is freely granted,
    provided that this notice is preserved.

## fast_core, susie_fast

The long-double sums, `exp`, `log`, `pow`, R's normal distribution functions, `lm` and the
answer-key harness come from fast_core (https://github.com/fast-genetics/fast_core,
GPL-3.0-or-later), which lists its own sources. `src/tabix.rs`, `src/pread.rs` and
`src/fread.rs` were taken from susie_fast (https://github.com/fast-genetics/susie_fast,
GPL-3.0-or-later). `validation/golden/lib.R`, `parse_exact.py` and `check_inputs.py` were
taken from mr_fast (https://github.com/fast-genetics/mr_fast, GPL-3.0-only for the tool; these
helper scripts are used here with the same authorship).

## Rust crates

zune-inflate (MIT, Apache-2.0 or Zlib), flate2 (MIT or Apache-2.0), memchr (MIT or
Unlicense), rayon (MIT or Apache-2.0), md-5 (MIT or Apache-2.0).
