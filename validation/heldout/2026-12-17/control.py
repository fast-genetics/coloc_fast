"""Deliberately change one byte in a copy of an answer."""
from compare import table, reference
from pathlib import Path
import tempfile

source = reference / "pair0.summary.tsv"
data = bytearray(source.read_bytes())
i = data.index(b"0x", data.index(b"\n")) + 2
data[i] = ord("2") if data[i] != ord("2") else ord("3")
with tempfile.TemporaryDirectory(dir="work") as d:
    modified = Path(d) / source.name
    modified.write_bytes(data)
    assert not table(source, source)
    diff = table(source, modified)
    assert "row 1 nsnps" in diff
    print("changed byte", i, diff)

