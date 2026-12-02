#!/usr/bin/env python3
"""Compare coloc.susie of R (susie_pipeline.R) with `coloc_fast susie` (susie_fast_run.sh).

  susie_compare.py PAIRS.tsv R_DIR FAST_DIR

Per pair: the summary (one row per pair of credible sets: the hits, the five posterior
probabilities, the two indices) and the per-variant table, every number by its bits; and
whether both report no credible sets, or the same error; and the text of the warnings."""
import csv, math, os, sys
pairs, rdir, fdir = sys.argv[1:4]
def table(path):
    with open(path) as f: return [l.rstrip("\n").split("\t") for l in f]
def same(a, b):
    """a: R's cell (hexadecimal for doubles), b: coloc_fast's cell (shortest decimal that reads back)"""
    if a == b: return True
    try: x = float.fromhex(a) if "0x" in a else float(a)
    except ValueError: return False
    try: y = float(b)
    except ValueError: return False
    return x == y or (math.isnan(x) and math.isnan(y))
def diff(ta, tb):
    if len(ta) != len(tb): return f"{len(ta)} against {len(tb)} lines"
    for i, (ra, rb) in enumerate(zip(ta, tb)):
        if len(ra) != len(rb): return f"line {i + 1}: {len(ra)} against {len(rb)} columns"
        for j, (a, b) in enumerate(zip(ra, rb)):
            if not same(a, b): return f"line {i + 1}, column {j + 1}: {a} against {b}"
    return None
n = ident = nosets = errors = rows = cells = warned = 0; bad = []
def words(t): return " ".join(t.replace("Warning: ", " ").split())
for p in csv.DictReader(open(pairs), delimiter="\t"):
    k = p["k"]; n += 1
    rs = table(os.path.join(rdir, k + ".summary.tsv"))
    fpath = os.path.join(fdir, k + ".summary.tsv")
    err = open(os.path.join(fdir, k + ".stderr.txt")).read() if os.path.exists(os.path.join(fdir, k + ".stderr.txt")) else ""
    if rs and rs[0][0].startswith("Error:"):
        ok = rs[0][0][7:].split("\n")[0] in err; errors += ok
        if not ok: bad.append((k, "the original stops: " + rs[0][0]))
        ident += ok; continue
    if not os.path.exists(fpath): bad.append((k, "no output of coloc_fast: " + err[:200])); continue
    fs = table(fpath)
    d = diff(rs, fs)
    if d is None and len(rs) == 2 and rs[1] == ["NA"]: nosets += 1
    elif d is None:
        rr, fr = table(os.path.join(rdir, k + ".results.tsv")), table(os.path.join(fdir, k + ".results.tsv"))
        d = diff(rr, fr)
        if d is None: rows += len(rs) - 1; cells += (len(rr) - 1) * (len(rr[0]) - 1)
        else: d = "per-variant table, " + d
    rw = words(open(os.path.join(rdir, k + ".warnings.txt")).read())
    if d is None and rw != words(err): d = f"warnings: '{rw[:150]}' against '{words(err)[:150]}'"
    warned += bool(rw)
    if d is None: ident += 1
    else: bad.append((k, d))
for k, d in bad[:20]: print(f"pair {k}: {d}")
print(f"{n} pairs: {ident} identical ({nosets} of them without credible sets in a trait, {errors} stopping with the same error), {len(bad)} different; "
      f"{rows} pairs of credible sets and {cells} per-variant posteriors compared; {warned} pairs with warnings, their text compared")
