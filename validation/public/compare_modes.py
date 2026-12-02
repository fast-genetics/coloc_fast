#!/usr/bin/env python3
"""The default mode against the exact mode on the pairs of a batch run.

  compare_modes.py EXACT.tsv DEFAULT.tsv

Counts the pairs whose five posterior probabilities are not the same doubles, gives the
largest difference, and lists every pair where something that is not a number differs (the
status, the number of variants, the number of warnings). Exit status 1 if such a pair exists."""
import csv, sys
def load(p):
    return {(r["region_id"], r["tissue"], r["gene"]): r for r in csv.DictReader(open(p), delimiter="\t", quoting=csv.QUOTE_NONE)}
a, b = load(sys.argv[1]), load(sys.argv[2])
H = ["H0", "H1", "H2", "H3", "H4"]
n = same = discrete = 0; worst = 0.0; worst_rel = 0.0; at = None
for k, x in a.items():
    y = b.get(k)
    if y is None or any(x[c] != y[c] for c in ("status", "nsnps", "n_warnings")):
        discrete += 1
        if discrete <= 5: print("DISCRETE DIFFERENCE", "|".join(k), None if y is None else [(x[c], y[c]) for c in ("status", "nsnps", "n_warnings")])
        continue
    if x["status"] != "ok": continue
    n += 1
    if all(x[h] == y[h] for h in H): same += 1; continue
    for h in H:
        u, v = float.fromhex(x[h]), float.fromhex(y[h])
        d = abs(u - v)
        if d > worst: worst, at = d, k
        if max(abs(u), abs(v)) > 0: worst_rel = max(worst_rel, d / max(abs(u), abs(v)))
extra = sum(1 for k in b if k not in a)
print(f"{n} pairs with a result in both modes: {same} with the same five numbers to the last bit, {n - same} not; largest difference of a posterior probability {worst:.3g} (relative {worst_rel:.3g}){' at ' + '|'.join(at) if at else ''}")
print(f"pairs with a discrete difference: {discrete}; pairs only in the default mode: {extra}")
sys.exit(1 if discrete or extra else 0)
