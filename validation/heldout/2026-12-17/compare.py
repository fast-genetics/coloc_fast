"""Report first differences and hashes, retaining the original order of calls."""
import csv
import hashlib
from pathlib import Path
import struct
import sys

reference = Path("work/expected")


index = {}


def files(folder, name):
    if folder not in index:
        groups = {}
        for path in folder.iterdir():
            case, _, suffix = path.name.partition(".")
            groups.setdefault(case, {})[suffix] = path
        index[folder] = groups
    return index[folder][name]


def digest(parts):
    h = hashlib.sha256()
    for name, path in sorted(parts.items()):
        h.update(name.encode()+b"\0"+path.read_bytes()+b"\0")
    return h.hexdigest()


def number(x):
    if x == "NA":
        return "NA"
    if x.lower().lstrip("-") == "nan":
        return "NaN"
    try:
        value = float.fromhex(x) if "0x" in x.lower() else float(x)
        return struct.pack(">d", value)
    except ValueError:
        return x


def read(path):
    with path.open() as f:
        return list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def table(a, b, batch=False, omit_priors=False):
    left, right = read(a), read(b)
    if not left or not right:
        return "empty table"
    expected, actual = left[0], right[0]
    if omit_priors:
        keep = [i for i,k in enumerate(expected) if k not in ("p1","p2","p12")]
        left = [[r[i] for i in keep] for r in left]
        expected = left[0]
    if batch and "priors" in actual:
        actual.extend(["p1","p2","p12"])
        for row in right[1:]:
            row.extend(row[actual.index("priors")].split())
    if sorted(expected) != sorted(actual) and not batch:
        return f"columns {expected} != {actual}"
    for col in expected:
        if col not in actual:
            return "missing column "+col
    if len(left) != len(right):
        return f"row count {len(left)-1} != {len(right)-1}"
    order = [actual.index(k) for k in expected]
    for i, (ra, rb) in enumerate(zip(left[1:], right[1:]), 1):
        if len(ra) != len(expected) or len(rb) != len(actual):
            return f"ragged row {i}"
        for k, v, j in zip(expected, ra, order):
            w = rb[j]
            if k not in ("snp","hit","hit1","hit2","region_id","tissue","gene","pass"):
                if number(v) == number(w):
                    continue
            if v != w:
                return f"row {i} {k} {v} != {w}"
    return ""


def variant_digest(path):
    # Map the reference IDs to the QTL ref:alt convention. Each input
    # position is unique, so adding the position column leaves the join intact.
    header, *rows = read(path)
    for r in rows:
        chrom, pos, *_ = r[0].split(":")
        r[0] = f"{chrom}:{pos}:" + ("A:C" if int(pos)%2==0 else "C:A")
        r.insert(1, pos)
    header.insert(1,"position")
    data = "".join("r$"+col+" "+" ".join(r[i] for r in rows)+"\n" for i,col in enumerate(header))
    return hashlib.md5(data.encode()).hexdigest()


def compare(left, right, method, oracle=False):
    a, b = left["status"].read_bytes(), right["status"].read_bytes()
    if method=="batch" and oracle and "tsv" in right:
        data = read(right["tsv"])
        if len(data)==2:
            fields = dict(zip(*data))
            warnings = a.decode().count("Warning: ")
            if fields["n_warnings"] != str(warnings) or fields["status"]!="ok" or fields["message"]:
                yield "batch status or warning count"
            if fields["results_md5"] != "-":
                lines = a.decode()[2:].replace("Warning: ","")
                if hashlib.md5(lines.encode()).hexdigest()!=fields["warnings_md5"]:
                    yield "batch warnings digest"
                if variant_digest(left["variants.tsv"]) != fields["results_md5"]:
                    yield "batch variants digest"
        a = a.splitlines()[0]
        b = b.splitlines()[0]
    if a != b:
        i = next((i for i, (x,y) in enumerate(zip(a,b)) if x!=y), min(len(a),len(b)))
        yield f"status byte {i} {a[i:i+36]!r} != {b[i:i+36]!r}"
    for key in sorted(left.keys() - {"status"}):
        if oracle and key=="variants.tsv":
            continue
        dest = key
        if oracle and key in ("batch.tsv","fine.tsv","grid.tsv"):
            dest = "tsv"
        if dest not in right:
            yield "missing "+dest
            continue
        diff = table(left[key], right[dest], method=="batch" and oracle,
                     oracle and method in ("bf","finemap-bf","susie") and key=="summary.tsv")
        if diff:
            yield key+" "+diff
    if method=="batch" and oracle:
        if "batch.tsv" not in left and ("tsv" not in right or len(read(right["tsv"]))!=1):
            yield "expected header only"
    else:
        for extra in sorted(right.keys() - left.keys()):
            if oracle and extra=="tsv" and ("fine.tsv" in left or "grid.tsv" in left):
                continue
            yield "unexpected "+extra


def main():
    folder = Path(sys.argv[1])
    print("call\tmethod\texact_sha256\tdefault_sha256\texact_vs_R\tdefault_vs_R\tdefault_vs_exact")
    for line in Path("work/calls").read_text().splitlines():
        name, method, *_ = line.split("\t")
        original, exact, default = [files(d,name) for d in
                                    (reference, folder/"exact", folder/"default")]
        differences = [" | ".join(compare(x,y,method,oracle)) or "OK" for x,y,oracle in
                       [(original,exact,True),(original,default,True),(exact,default,False)]]
        print(name, method, digest(exact), digest(default), *differences, sep="\t")


if __name__=="__main__":
    main()

