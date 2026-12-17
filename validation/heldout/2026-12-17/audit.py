"""Compare the default with a separate R run using the three documented changes."""
from compare import Path, files, compare, sys

for line in Path("work/calls").read_text().splitlines():
    name, method, *_ = line.split("\t")
    expected = files(Path("work/diagnostic"), name)
    got = files(Path(sys.argv[1]) / "default", name)
    diff = list(compare(expected, got, method, True))
    if diff:
        print(name, *diff)

