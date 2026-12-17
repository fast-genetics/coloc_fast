"""Make a separate, diagnostic calculation using the documented default settings."""
from pathlib import Path
import csv

folder = Path("work/nearest")
folder.mkdir(exist_ok=True)
for path in Path("work/inputs").glob("*.tsv"):
    with path.open() as source, (folder / path.name).open("w") as dest:
        rows = csv.reader(source, delimiter="\t")
        out = csv.writer(dest, delimiter="\t", lineterminator="\n")
        names = next(rows)
        out.writerow(names)
        for row in rows:
            for i, x in enumerate(row):
                if names[i] == "snp":
                    continue
                try:
                    row[i] = float(x).hex()
                except ValueError:
                    pass
            out.writerow(row)
source = Path("reference.R").read_text()
source = source.replace("fread(", "nearest(")
source = source.replace("do.call(coloc.abf,", "do.call(original,")
source = source.replace("x <- sensitivity(", "x <- grid(")
source = source.replace("previous <- list()", 'source("defaults.R")\nprevious <- list()')
(folder / "diagnose.R").write_text(source)

