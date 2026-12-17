#!/usr/bin/env python3
"""Compare the pairs of the R pipeline (stock_pipeline.R) with those of `coloc_fast batch`.

  compare.py STOCK.tsv[,STOCK2.tsv...] FAST.tsv[,FAST2.tsv...] [--require-digests]

A pair agrees if both have it with the same status and, for a result, the same number of
variants, the same five posterior probabilities and priors with every bit, the same number of
warnings and, where the original supplies digests, the same MD5 of the warnings and of the whole
table coloc.abf returns. Prints the counts and the first differences; exit status 1 if any."""
import argparse, sys
from batch_rows import load

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("stock")
parser.add_argument("fast")
parser.add_argument("--require-digests", action="store_true", help="require digests on every successful pair")
args = parser.parse_args()
a = load(args.stock.split(","), stock=True, require_digests=args.require_digests)
b = load(args.fast.split(","), require_digests=args.require_digests)
cols = ["status", "nsnps", "H0", "H1", "H2", "H3", "H4", "priors", "n_warnings"]
same = diff = 0; shown = 0; digests = 0
for k in a:
    if k not in b: diff += 1; continue
    x, y = a[k], b[k]
    bad = [c for c in (cols if x["status"] == "ok" else ["status"]) if x.get(c) != y.get(c)]
    if x["status"] == "error" and x.get("message", "") != y.get("message", ""): bad.append("message")
    for c in ("warnings_md5", "results_md5"):
        if x["status"] == "ok" and x.get(c) not in ("-", "", "NA", None):
            digests += c == "results_md5" and y.get(c) not in ("-", "", "NA", None)
            if x[c] != y.get(c): bad.append(c)
    if bad:
        diff += 1
        if shown < 8: shown += 1; print("DIFFERENT", "|".join(k), ",".join(bad), [(x.get(c), y.get(c)) for c in bad[:2]])
    else: same += 1
only_b = sum(1 for k in b if k not in a)
errors = sum(1 for r in a.values() if r["status"] == "error")
print(f"{len(a)} pairs of the original ({errors} stop with an error), {len(b)} of coloc_fast: {same} identical, {diff} different or missing, {only_b} only in coloc_fast; {digests} compared with the digest of the whole result")
sys.exit(1 if diff or only_b else 0)
