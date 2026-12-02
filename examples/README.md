# A runnable example

Synthetic tables (they are cases of the bundled answer key):

* `trait1.tsv`, `trait2.tsv`: two traits on the same 90 variants, with the columns coloc
  names (`snp`, `position`, `beta`, `varbeta`, `MAF`, `pvalues`);
* `lbf1.tsv`, `lbf2.tsv`: log Bayes factors of three and two credible sets on 120 variants,
  as two SuSiE fits give them (`lbf_variable`), with a column `null`.

```bash
examples/run.sh ./coloc_fast
```

runs `abf`, `sensitivity`, `finemap` and `bf` in the default mode and compares what they
write with `expected/`. The first lines it prints are the summary of the colocalisation:
the number of variants, the posterior probabilities of H0 to H4, and the priors.

`where.rs` is not part of the example: it is a small timing aid for developers
(`cargo run --release --example where`).
