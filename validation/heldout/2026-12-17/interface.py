"""Account separately for the omitted R priors, and verify batch metadata."""
from compare import Path, csv, files, number, read, reference, sys

folder = Path(sys.argv[1])
omitted = []
for line in Path("work/calls").read_text().splitlines():
    name, method, *args = line.split("\t")
    expected = files(reference, name)
    if method == "batch":
        for mode in ("exact", "default"):
            actual = files(folder / mode, name)
            header, *rows = read(actual["tsv"])
            assert len(header) == 18 and header[-1] == "message"
            for row in rows:
                assert len(row) == len(header)
                r = dict(zip(header, row))
                for k in ("results_md5", "warnings_md5"):
                    assert (r[k] != "-") == ("--digest" in args)
                assert float(r["PP.H4"]) == float(format(float.fromhex(r["H4"]), ".6g"))
    if method not in ("bf", "finemap-bf", "susie"):
        continue
    header, *rows = read(expected["summary.tsv"])
    missing = [k for k in ("p1", "p2", "p12") if k in header]
    if not missing:
        continue
    for k in missing:
        option = "--" + k
        value = args[args.index(option)+1] if option in args else ("5e-6" if k == "p12" else "1e-4")
        assert all(number(row[header.index(k)]) == number(value) for row in rows)
    for mode in ("exact", "default"):
        got = read(files(folder / mode, name)["summary.tsv"])[0]
        assert set(header) - set(got) == set(missing)
    omitted.append(name)
print("R priors absent in the CLI summary, verified against arguments and defaults",len(omitted))
print(*omitted, sep="\n")

