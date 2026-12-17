"""Write the manifest to stdout. Recompute it to check a regenerated set."""
import hashlib
from pathlib import Path

work = Path("work")
print("Output prefixes are case names within each mode. Batch uses CASE.tsv.")
print("Each call runs with --out and both with and without --exact.")
print((work / "calls").read_text(), end="")
for file in [Path("conditions.txt"), Path("prepare.sh"), Path("generate.py"),
             Path("reference.sh"), Path("reference.R"), Path("freeze.py"),
             work / "1Data.R", work / "simulate.py", work / "calls",
             *sorted(work.glob("sim.trait*.sumstats.tsv")),
             *sorted((work / "inputs").iterdir()), *sorted((work / "expected").iterdir())]:
    print(hashlib.sha256(file.read_bytes()).hexdigest(), file)

