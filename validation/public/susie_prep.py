#!/usr/bin/env python3
"""Inputs for coloc.susie on public data: pairs of a GWAS locus and a gene, with their LD.

  susie_prep.py CAMPAIGN.tsv LOCI.tsv DATASETS.tsv PANEL_PREFIX SUSIE_FAST OUTDIR [pairs=120] [max_variants=1000]

CAMPAIGN.tsv is the output of `coloc_fast batch` on the public campaign. Pairs are taken from
it at even steps among those where coloc.abf puts more than 0.8 on "both traits have a signal"
(H3 + H4) with 300 to 1,500 common variants. For each pair the variants are those of the GWAS
window, of the gene and of the LD panel (PANEL_PREFIX with {chr}, a PLINK1 fileset per
chromosome whose ids are chr:pos:ref:alt, e.g. 1000 Genomes on GRCh38); the first
max_variants by position if there are more. Effects are those of the alternative allele in
both tables (the GWAS effect is turned where its effect allele is the reference). The LD
matrix is `susie_fast ld` (plink2's correlation, panel MAF >= 0.01). Written per pair:
OUTDIR/<k>/d1.tsv, d2.tsv (snp position beta varbeta MAF) and ld.tsv (the matrix, the header
names the variants), and OUTDIR/pairs_all.tsv (k, region, tissue, gene, type1, N1, N2, variants,
and the iterations each of the two SuSiE fits needs, 0 if more than 10,000).

runsusie() of coloc fits with 100 iterations and, if SuSiE has not converged, again with
10,000, then 1,000,000, and so on without an end. A fit that needs more than 10,000 takes
the original hours or does not finish, so OUTDIR/pairs.tsv, the list that is run, holds only
the pairs whose two fits converge within 10,000 (found here with susie_fast).
Needs tabix and numpy. The filters of the rows are those of stock_pipeline.R."""
import csv, gzip, os, subprocess, sys
import numpy as np

camp, loci_f, sets_f, panel, susie_fast, out = sys.argv[1:7]
want = int(sys.argv[7]) if len(sys.argv) > 7 else 120
cap = int(sys.argv[8]) if len(sys.argv) > 8 else 1000
loci = {r["region_id"]: r for r in csv.DictReader(open(loci_f), delimiter="\t")}
sets = {r["tissue"]: r["path"] for r in csv.DictReader(open(sets_f), delimiter="\t")}
cand = []
for r in csv.DictReader(open(camp), delimiter="\t"):
    if r["status"] != "ok": continue
    if float.fromhex(r["H3"]) + float.fromhex(r["H4"]) > 0.8 and 300 <= int(r["nsnps"]) <= 1500:
        cand.append((r["region_id"], r["tissue"], r["gene"]))
step = max(1, len(cand) // want)
chosen = cand[::step][:want]
heads = {}
def header(path):
    if path not in heads:
        with gzip.open(path, "rt") as f: heads[path] = f.readline().rstrip("\n").split("\t")
    return heads[path]
def tabix(path, chrom, start, end):
    h = header(path)
    o = subprocess.run(["tabix", path, f"{chrom}:{start}-{end}"], capture_output=True, text=True, check=True).stdout
    return [dict(zip(h, l.split("\t"))) for l in o.splitlines()]
def num(x):
    try: return float(x)
    except ValueError: return None
os.makedirs(out, exist_ok=True)
pairs = open(os.path.join(out, "pairs.tsv"), "w"); every = open(os.path.join(out, "pairs_all.tsv"), "w")
pairs.write("k\tregion_id\ttissue\tgene\ttype1\tN1\tN2\tvariants\n")
every.write("k\tregion_id\ttissue\tgene\ttype1\tN1\tN2\tvariants\titerations1\titerations2\n")
def iterations(d, name, n):
    """the iterations the fit of one trait needs: 100 first, then 10,000, as runsusie does; 0 if more"""
    t = np.loadtxt(os.path.join(d, name + ".tsv"), skiprows=1, usecols=(2, 3))
    (t[:, 0] / np.sqrt(t[:, 1])).tofile(os.path.join(d, "z.f64"))
    for it in (100, 10000):
        subprocess.run([susie_fast, "fit", "--exact", "--z-bin", os.path.join(d, "z.f64"), "--ld", os.path.join(d, "ld.f64"), "--ld-format", "f64", "--threads", "1",
                        "--n", str(n), "--max-iter", str(it), "--out-bin", os.path.join(d, "fit"), "--seed", "1"], capture_output=True)
        try: m = np.fromfile(os.path.join(d, "fit", "meta.f64"))
        except OSError: return -1
        if m[3] != 0: return int(m[4])
    return 0
k = 0; kept = 0
for region, tissue, gene in chosen:
    L = loci[region]
    g = {}; n1 = 0; cc = "cases" in header(L["sumstats"])
    for r in tabix(L["sumstats"], L["chr"], L["start"], L["end"]):
        b, se, f = num(r["beta"]), num(r["standard_error"]), num(r["effect_allele_frequency"])
        if b is None or se is None or f is None or se <= 0 or not 0 < f < 1: continue
        n1 = max(n1, int(float(r["n"])))
        pos, ea, oa = r["base_pair_location"], r["effect_allele"], r["other_allele"]
        g.setdefault(f"chr{r['chromosome']}:{pos}:{oa}:{ea}", (r["beta"], r["standard_error"], f, 1))
        g.setdefault(f"chr{r['chromosome']}:{pos}:{ea}:{oa}", (r["beta"], r["standard_error"], f, -1))
    e = {}; n2 = 0
    for r in tabix(sets[tissue], L["chr"], L["start"], L["end"]):
        if r["molecular_trait_id"] != gene: continue
        b, se, f = num(r["beta"]), num(r["se"]), num(r["maf"])
        if b is None or se is None or f is None or se <= 0 or not 0 < f < 1: continue
        n2 = max(n2, int(float(r["an"])) // 2)
        e.setdefault(f"chr{r['chromosome']}:{r['position']}:{r['ref']}:{r['alt']}", (r["beta"], r["se"], f, int(r["position"])))
    ids = sorted((v for v in e if v in g), key=lambda v: e[v][3])[:cap]
    if len(ids) < 100: continue
    k += 1
    d = os.path.join(out, str(k)); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "ids.txt"), "w") as f: f.write("\n".join(ids) + "\n")
    subprocess.run([susie_fast, "ld", "--bfile", panel, "--region", f"{L['chr']}:{L['start']}-{L['end']}", "--variants", os.path.join(d, "ids.txt"),
                    "--maf", "0.01", "--out", os.path.join(d, "panel"), "--threads", "2"], check=True, capture_output=True)
    keep = open(os.path.join(d, "panel.ld.vars")).read().split()
    R = np.fromfile(os.path.join(d, "panel.ld.f32"), dtype=np.float32).reshape(len(keep), len(keep))
    ok = ~np.isnan(R).any(axis=0)
    keep = [v for v, o in zip(keep, ok) if o]; R = R[np.ix_(ok, ok)]
    with open(os.path.join(d, "d1.tsv"), "w") as f1, open(os.path.join(d, "d2.tsv"), "w") as f2:
        f1.write("snp\tposition\tbeta\tvarbeta\tMAF\n"); f2.write("snp\tposition\tbeta\tvarbeta\tMAF\n")
        for v in keep:
            b, se, f, sign = g[v]
            f1.write(f"{v}\t{e[v][3]}\t{repr(sign * float(b))}\t{repr(float(se) ** 2)}\t{repr(min(f, 1 - f))}\n")
            b, se, f, pos = e[v]
            f2.write(f"{v}\t{pos}\t{b}\t{repr(float(se) ** 2)}\t{repr(f)}\n")
    with open(os.path.join(d, "ld.tsv"), "w") as f:
        f.write("\t".join(keep) + "\n")
        for row in R: f.write("\t".join(str(x) for x in row) + "\n")
    np.loadtxt(os.path.join(d, "ld.tsv"), skiprows=1).tofile(os.path.join(d, "ld.f64"))
    i1, i2 = iterations(d, "d1", n1), iterations(d, "d2", n2)
    line = f"{k}\t{region}\t{tissue}\t{gene}\t{'cc' if cc else 'quant'}\t{n1}\t{n2}\t{len(keep)}"
    every.write(f"{line}\t{i1}\t{i2}\n"); every.flush()
    if i1 != 0 and i2 != 0: kept += 1; pairs.write(line + "\n"); pairs.flush()
pairs.close(); every.close()
print(f"{k} pairs written to {out}, {kept} of them with two fits that converge within 10,000 iterations")
