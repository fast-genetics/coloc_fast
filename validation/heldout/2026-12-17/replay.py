"""Verify the frozen set, then run the two modes once each into new directories."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys

program = Path(sys.argv[1]).resolve()
out = Path(sys.argv[2])
assert subprocess.check_output([sys.executable, "freeze.py"]) == Path("manifest").read_bytes()
out.mkdir()
env = dict(os.environ, LC_ALL="C.UTF-8", OMP_NUM_THREADS="1")
for exe in (program, Path(__import__("shutil").which("susie_fast"))):
    print(exe.name, hashlib.sha256(exe.read_bytes()).hexdigest(), flush=True)
for mode in ("exact", "default"):
    folder = out / mode
    folder.mkdir()
    for line in Path("work/calls").read_text().splitlines():
        name, method, *args = line.split("\t")
        if "--summary" in args:
            j = args.index("--summary")+1
            args[j] = str(folder / args[j])
        prefix = folder / (name+".tsv" if method=="batch" else name)
        if mode=="exact":
            args.append("--exact")
        r = subprocess.run([program, method, *args, "--out", prefix],
                           env=env, capture_output=True, timeout=120)
        (folder / (name+".status")).write_bytes(str(r.returncode).encode()+b"\n"+r.stderr)
        if r.stdout:
            (folder / (name+".stdout")).write_bytes(r.stdout)
    print(mode, "finished", flush=True)

