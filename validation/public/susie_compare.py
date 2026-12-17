#!/usr/bin/env python3
"""Compare coloc.susie of R (susie_pipeline.R) with coloc_fast susie (susie_fast_run.sh).

  susie_compare.py PAIRS.tsv R_DIR FAST_DIR

Check both tables, the no-set result, errors and warnings. Exit 1 on a difference
or missing evidence, including when the expected stderr file should be empty.
"""
import csv
from pathlib import Path
import struct
import sys


def same(a, b):
    """R writes hexadecimal doubles, coloc_fast writes round-tripping decimals."""
    if a == b:
        return True
    try:
        x = float.fromhex(a) if "0x" in a else float(a)
        return struct.pack(">d", x) == struct.pack(">d", float(b))
    except (ValueError, OverflowError):
        return False


def table(path):
    with path.open() as f:
        rows = list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    if len(rows) < 2 or not rows[0] or any(len(r) != len(rows[0]) for r in rows):
        raise ValueError(f"empty or malformed {path.name}")
    return rows


def check_table(ref, fast):
    if len(ref) != len(fast):
        raise ValueError(f"{len(ref)} against {len(fast)} lines")
    if ref[0] != fast[0]:
        raise ValueError("different columns")
    for i, (ra, rb) in enumerate(zip(ref[1:], fast[1:]), 2):
        for col, a, b in zip(ref[0], ra, rb):
            if col in ("snp", "hit1", "hit2"):
                ok = a == b
            else:
                ok = same(a, b)
            if not ok:
                raise ValueError(f"line {i}, column {col}: {a} against {b}")


def check_pair(k, rdir, fdir):
    summary = k + ".summary.tsv"
    results = k + ".results.tsv"
    expected = (rdir / summary).read_text()
    warnings = (rdir / (k + ".warnings.txt")).read_text()
    stderr = (fdir / (k + ".stderr.txt")).read_text()
    # R writes one condition per entry, including any continuation lines.
    # The CLI additionally prefixes the first line of each warning.
    error = expected.startswith("Error: ")
    if error:
        if not stderr.endswith(expected):
            raise ValueError(f"expected {expected[:150]!r}, got {stderr[:150]!r}")
        stderr = stderr[:-len(expected)]
    if (stderr and not stderr.startswith("Warning: ")) or stderr.replace("\nWarning: ", "\n").removeprefix("Warning: ") != warnings:
        raise ValueError(f"warnings {warnings[:150]!r} against {stderr[:150]!r}")
    if error:
        if (fdir / summary).exists() or (fdir / results).exists():
            raise ValueError("unexpected output after error")
        return 0, 1, 0, 0, bool(warnings)
    ref = table(rdir / summary)
    check_table(ref, table(fdir / summary))
    if ref == [["nsnps"], ["NA"]]:
        if (fdir / results).exists():
            raise ValueError("unexpected per-variant table without credible sets")
        return 1, 0, 0, 0, bool(warnings)
    variants = table(rdir / results)
    check_table(variants, table(fdir / results))
    return 0, 0, len(ref)-1, (len(variants)-1)*(len(variants[0])-1), bool(warnings)


pairs, rdir, fdir = map(Path, sys.argv[1:4])
seen = set()
nosets = errors = rows = cells = warned = 0
bad = []
with pairs.open() as f:
    for p in csv.DictReader(f, delimiter="\t"):
        k = p.get("k")
        if not k or k in seen:
            sys.exit(f"missing or duplicate pair ID {k!r}")
        seen.add(k)
        try:
            empty, error, nr, nc, warn = check_pair(k, rdir, fdir)
        except (OSError, ValueError) as exc:
            bad.append((k, str(exc)))
            continue
        nosets += empty
        errors += error
        rows += nr
        cells += nc
        warned += warn
if not seen:
    sys.exit("no pairs supplied")
for k, d in bad[:20]:
    print(f"pair {k}: {d}")
n = len(seen)
print(f"{n} pairs: {n-len(bad)} identical ({nosets} of them without credible sets in a trait, {errors} stopping with the same error), {len(bad)} different; "
      f"{rows} pairs of credible sets and {cells} per-variant posteriors compared; {warned} pairs with warnings, their text compared")
sys.exit(1 if bad else 0)
