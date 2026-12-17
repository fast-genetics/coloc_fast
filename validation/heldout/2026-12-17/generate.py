"""Generate inputs and calls. Run from the review directory after prepare.sh."""
import csv
import itertools
import random
import re
from pathlib import Path

rng = random.Random(8172401)
root = Path("work")
base = root / "inputs"
base.mkdir(exist_ok=True)
calls = []


def table(name, header, rows):
    path = base / (name + ".tsv")
    with path.open("w") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows([header, *rows])
    return str(path)


def call(name, method, **opts):
    args = [method]
    for opt, val in opts.items():
        if val is not None:
            args.append("--" + opt.replace("_", "-"))
            if val is not True:
                args.append(str(val))
    calls.append([name, *args])


def trait(path, i="", kind="quant", n=1624, s=None, sdy=None):
    return {k+i: v for k, v in dict(d=path, type=kind, n=n, s=s, sdy=sdy).items()}


def priors(i):
    return {k: rng.choice(["0.00002", "0.00031", "0.000057", "0.0001"])
            for j, k in enumerate(("p1", "p2", "p12")) if i & (1 << j)}


public = (root / "1Data.R").read_text()


def vector(name):
    numbers = re.search(r"^"+name+r" <- c\(([^)]+)\)", public, re.M)[1]
    return list(map(float, numbers.split(",")))


header = ["snp", "beta", "varbeta"]
for a, b in itertools.permutations(["trig", "hdlc", "chdlodds"], 2):
    args = {}
    for i, x in enumerate([a, b], 1):
        rows = [(f"lipid{j}", effect, se**2) for j, (effect, se) in
                enumerate(zip(vector(x), vector(x+"se")), 1)]
        cc = x == "chdlodds"
        args.update(trait(table(x, header, rows), str(i), "cc" if cc else "quant",
                          None, None, None if cc else 1))
    call(a+"_"+b, "abf", **args)

sim = [list(csv.DictReader((root / f"sim.trait{i}.sumstats.tsv").open(), delimiter="\t"))
       for i in (1, 2)]
for i in range(1344):
    opts = {}
    single = i % 5 == 1
    for t in range(1 if single else 2):
        offset = (i*41) % 900
        data = sim[t][offset:offset+rng.randrange(8, 80)]
        if t:
            rng.shuffle(data)
        cc = rng.random() < .4
        p = rng.random() < .4
        pos = rng.random() < .5
        nv = rng.random() < .15
        h = (["snp", "pvalues"] if p else header) + ["MAF"]
        h += ["position"] * pos + ["N"] * nv
        rows = []
        for d in data:
            stats = [d["p_value"]] if p else [d["beta"], float(d["standard_error"])**2]
            rows.append([d["rsid"], *stats, d["effect_allele_frequency"]]
                        + [d["base_pair_location"]] * pos + [rng.randint(1300, 1624)] * nv)
        opts.update(trait(table(f"region{i}_{t}", h, rows), "" if single else str(t+1),
                          "cc" if cc else "quant", None if nv else 1624, .28 if cc else None,
                          None if cc or p or rng.random() < .5 else 1.2))
    if single:
        call(f"fine{i}", "finemap", **opts, **priors(i & 1))
    else:
        call(f"pair{i}", "abf", **opts, **priors(i % 8))
        if i < 100 and not i % 2:
            call(f"grid{i}", "sensitivity", summary=f"pair{i}.summary.tsv",
                 rule=rng.choice(["H4 > 0.5", "H4 > 0.9 & H4/H3 > 3",
                                  "H0 + H1 < 0.5 | H4 > H3 * 2", "H4 - H2 >= 0.01"]))

normal = [["v10", .6, .01], ["v2", -.04, .001], ["v3", .21, .003]]
good = table("base", header, normal)
for name, rows in dict(missing=[["v3", "NA", .03]], duplicate=normal*2,
                       disjoint=[["v0", 1, .001]], singleton=normal[:1],
                       flip=[[s, -b, v] for s, b, v in normal],
                       zero=[["v3", 1, 0]], negative=[["v3", .1, -.01]],
                       extreme=[["v3", 90, .0001]], cut=normal+[["v4", .1]],
                       padded=[["00001", .5, .01], ["00002", .3, .01]]).items():
    call(name, "abf", **trait(good, "1", sdy=1),
         **trait(table(name, header, rows), "2", "cc"))
for i, val in enumerate(["1e-420", "1e-320", "1e-250", "1", "1.8", "2.1", "-1", "NA"]):
    call(f"tail{i}", "finemap", **trait(table(f"tail{i}", ["snp", "pvalues", "MAF"],
         [["a", val, .2], ["b", .5, .4]]), kind="cc", s=.2))
for i, opts in enumerate([dict(s=1), dict(sdy=1, n=None), dict(n=None), dict(kind="bad")]):
    call(f"check{i}", "finemap", **trait(good, **opts))
for i in range(480):
    snps = [f"marker{j}" for j in range(rng.randrange(3, 25))]
    mats = []
    for t in range(2):
        cols = snps.copy()
        if t:
            rng.shuffle(cols)
            if i % 4 == 0:
                cols.pop()
            if i == 7:
                cols = ["other", "alt"]
        if rng.random() < .5:
            cols.append("null")
        mats.append(table(f"matrix{i}_{t}", cols,
                          [[round(rng.uniform(-12, 24), 6) for _ in cols]
                           for _ in range(rng.randint(1, 4))]))
    if i % 3 == 0:
        call(f"singlebf{i}", "finemap-bf", bf=mats[0], **priors(i & 1))
    else:
        call(f"twoBF{i}", "bf", bf1=mats[0], bf2=mats[1], **priors(i % 8))

for i in range(150):
    n = rng.randrange(10, 36)
    names = [f"site{j}" for j in range(n)]
    options = {}
    for t in range(2):
        rho = rng.choice([0, .5, .75])
        if not t or i % 2:
            options["ld2" if t else "ld"] = table(f"corr{i}_{t}", names,
                [[rho**abs(j-k) for j in range(n)] for k in range(n)])
        rows = [(s, rng.gauss(0, .032) + (.38 if j == (i+t*(i%3)) % n and i else 0),
                 .0016) for j, s in enumerate(names)]
        options.update(trait(table(f"fit{i}_{t}", header, rows), str(t+1), sdy=1))
    call(f"susie{i}", "susie", **options, **priors(i%8), seed=i+1 if i%2 else None,
         susie_args="--L 3" if i%3 else None, max_iter=10000 if i%5==1 else None,
         no_repeat=True if i%5==1 else None)

# Only unambiguous biallelic sites. The effect allele swaps on alternating rows.
for i in range(2):
    table(f"batch{i}", list(sim[0][0]) if not i else
          "molecular_trait_id chromosome position ref alt maf beta se an".split(),
          [list(d.values()) if not i else ["geneX", 1, j+1, *(["A", "C"] if j%2 else ["C", "A"]),
           min(float(d["effect_allele_frequency"]), 1-float(d["effect_allele_frequency"])),
           d["beta"], d["standard_error"], 3248] for j, d in enumerate(sim[i][:128])])
loci = table("loci", "region_id chr start end sumstats".split(),
             [["block1", 1, 1, 128, "work/inputs/batch0.tsv.gz"]])
datasets = table("datasets", ["tissue", "path"], [["sample", "work/inputs/batch1.tsv.gz"]])
for i in range(6):
    call(f"batch{i}", "batch", loci=loci, datasets=datasets, threads=[None, 1, 3][i%3],
         first=1 if i==2 else None, last=1 if i==2 else None, digest=True if i==3 else None,
         min_common=150 if i==4 else None, **priors(7 if i==5 else 0))
with (root / "calls").open("w") as f:
    for c in calls:
        print(*c, sep="\t", file=f)
print(len(calls), "calls")

