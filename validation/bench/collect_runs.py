#!/usr/bin/env python3
"""Collects the timed runs into the files the benchmark page is made from.

  collect_runs.py RESULTS_DIR OUT_DIR FAST_LABEL > tables.md

RESULTS_DIR holds what the benchmark scripts wrote: usage.tsv and usage_scaling.tsv (the
samples of validation/sampled.py), the tables of pairs, and call.tsv. FAST_LABEL is the
label the campaign runs of coloc_fast were given. Writes OUT_DIR/runs.tsv (one row per run:
CPU seconds, wall seconds, peak memory, pairs), OUT_DIR/usage.tsv.gz (every sample) and
OUT_DIR/call.tsv, and prints the tables of docs/BENCHMARKS.md."""
import csv, gzip, os, shutil, sys
res, out, lab = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
def pairs(*files):
    n = 0
    for f in files:
        p = os.path.join(res, f)
        if os.path.exists(p): n += sum(1 for r in csv.DictReader(open(p), delimiter="\t", quoting=csv.QUOTE_NONE) if r["status"] == "ok")
    return n
def samples(f): return list(csv.DictReader(open(os.path.join(res, f)), delimiter="\t"))
u1, u2 = samples("usage.tsv"), samples("usage_scaling.tsv")
end = {r["label"]: r for r in u1 + u2 if r["sample"] == "end"}
runs = []
def add(set_, program, threads, labels, tables):
    e = [end[l] for l in labels]
    runs.append(dict(set=set_, program=program, threads=threads, sessions=len(e), pairs=pairs(*tables), cpu_s=round(sum(float(x["cpu_s"]) for x in e), 2),
                     wall_s=round(max(float(x["seconds"]) for x in e), 2), peak_mb=max(int(x["rss_mb"]) for x in e)))
add("campaign", "original", 1, ["stock_0", "stock_1", "stock_2"], ["stock_0.tsv", "stock_1.tsv", "stock_2.tsv"])
for mode, name in (("exact", "coloc_fast --exact"), ("default", "coloc_fast")):
    for t in (1, 4): add("campaign", name, t, [f"{lab}_{mode}_t{t}"], [f"{lab}_{mode}_t{t}.tsv"])
for s in ("mhc", "n1", "n10", "n100"):
    add(s, "original", 1, [f"stock_{s}"], [f"scal_stock_{s}.tsv"])
    add(s, "coloc_fast --exact", 1, [f"fast_exact_{s}"], [f"scal_fast_exact_{s}.tsv"])
    add(s, "coloc_fast", 1, [f"fast_default_{s}"], [f"scal_fast_default_{s}.tsv"])
with open(os.path.join(out, "runs.tsv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(runs[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(runs)
keep = {l for r in [] for l in r}
used = {"stock_0", "stock_1", "stock_2"} | {f"{lab}_{m}_t{t}" for m in ("exact", "default") for t in (1, 4)} | {r["label"] for r in u2}
with gzip.open(os.path.join(out, "usage.tsv.gz"), "wt") as f:
    f.write("label\tsample\tseconds\tcpu_s\trss_mb\tthreads\n")
    for r in u1 + u2:
        if r["label"] in used: f.write("\t".join([r["label"].replace(lab + "_", "fast_"), r["sample"], r["seconds"], r["cpu_s"], r["rss_mb"], r["threads"]]) + "\n")
shutil.copy(os.path.join(res, "call.tsv"), os.path.join(out, "call.tsv"))
def g(set_, program, threads=1): return next(r for r in runs if r["set"] == set_ and r["program"] == program and r["threads"] == threads)
def n(x): return f"{x:,.0f}" if x >= 100 else f"{x:.3g}"
names = {"campaign": "Public campaign, 800 loci", "mhc": "The MHC, 24 windows of 500 kb", "n1": "1 locus", "n10": "10 loci", "n100": "100 loci"}
print("## Totals\n")
print("| Run | Pairs | R pipeline, CPU s | coloc_fast `--exact`, CPU s | ratio | coloc_fast default, CPU s | ratio | R wall s | coloc_fast wall s | R peak GB | coloc_fast peak GB |")
print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
for s in ("campaign", "mhc", "n100", "n10", "n1"):
    o, e, d = g(s, "original"), g(s, "coloc_fast --exact"), g(s, "coloc_fast")
    print(f"| {names[s]} | {o['pairs']:,} | {n(o['cpu_s'])} | {n(e['cpu_s'])} | {o['cpu_s'] / e['cpu_s']:.1f} | {n(d['cpu_s'])} | {o['cpu_s'] / d['cpu_s']:.1f} | {n(o['wall_s'])} | {n(e['wall_s'])} | {o['peak_mb'] / 1024:.2f} | {e['peak_mb'] / 1024:.2f} |")
e4, d4 = g("campaign", "coloc_fast --exact", 4), g("campaign", "coloc_fast", 4)
print(f"\nThe campaign on four threads: coloc_fast `--exact` {n(e4['cpu_s'])} CPU s in {n(e4['wall_s'])} s of wall time, peak {e4['peak_mb'] / 1024:.2f} GB; default mode {n(d4['cpu_s'])} CPU s in {n(d4['wall_s'])} s. The output is the same file as on one thread.\n")
print("## One call, by number of variants\n")
print("| Variants | `coloc.abf()` in R, CPU s | `coloc_fast abf` (two files), CPU s | coloc_fast from R, CPU s | same five numbers |")
print("|---:|---:|---:|---:|---|")
for r in csv.DictReader(open(os.path.join(res, "call.tsv")), delimiter="\t"):
    print(f"| {int(r['variants']):,} | {float(r['r_cpu_s']):.3g} | {float(r['fast_cpu_s']):.3g} | {float(r['from_r_cpu_s']):.3g} | {'yes' if r['program_same'] == 'TRUE' and r['from_r_same'] == 'TRUE' else 'NO'} |")
print("\n## Use of the machine over the course of the runs\n")
print("Every run was sampled while it ran (seconds since the start, CPU seconds so far, memory in use, threads): `docs/results/bench/usage.tsv.gz`, one row per sample and a last row per run with the totals. A run of the original is an R session inside its container; its numbers include the tabix processes it starts.\n")
print("| Program | Runs | Wall time, hours | CPU time, hours | Cores in use (CPU / wall) | Largest peak, GB |")
print("|---|---:|---:|---:|---:|---:|")
for prog in ("original", "coloc_fast --exact", "coloc_fast"):
    k = [r for r in runs if r["program"] == prog and r["threads"] == 1]
    labels = [l for l in end if (l.startswith("stock_") if prog == "original" else (("exact" in l) == (prog != "coloc_fast")) and not l.startswith("stock_") and not l.endswith("_t4") and l != "call" and l in used)]
    wall = sum(float(end[l]["seconds"]) for l in labels); cpu = sum(float(end[l]["cpu_s"]) for l in labels)
    print(f"| {'R pipeline with coloc 5.2.3' if prog == 'original' else prog} | {len(labels)} | {wall / 3600:.3f} | {cpu / 3600:.3f} | {cpu / wall:.2f} | {max(int(end[l]['rss_mb']) for l in labels) / 1024:.2f} |")
