#!/bin/bash
# A runnable example on the synthetic tables of this directory: one colocalisation, its
# sensitivity to the prior, fine-mapping of one trait, and the pairs of credible sets of two
# SuSiE fits. Usage: examples/run.sh [path of coloc_fast] ; compares with examples/expected.
set -euo pipefail
C=${1:-coloc_fast}; D=$(cd "$(dirname "$0")" && pwd); O=$(mktemp -d)
"$C" abf --d1 "$D/trait1.tsv" --d2 "$D/trait2.tsv" --type1 quant --type2 quant --n1 5000 --n2 20000 --out "$O/pair" 2> "$O/pair.warnings.txt"
"$C" sensitivity --summary "$O/pair.summary.tsv" --rule 'H4 > 0.5' --out "$O/sensitivity"
"$C" finemap --d "$D/trait1.tsv" --type quant --n 5000 --out "$O/finemap" 2> /dev/null
"$C" bf --bf1 "$D/lbf1.tsv" --bf2 "$D/lbf2.tsv" --out "$O/sets"
cat "$O/pair.summary.tsv"
if [ "${2:-}" = "--write-expected" ]; then cp "$O"/* "$D/expected/"; echo "expected output written"; exit 0; fi
for f in "$D"/expected/*; do cmp "$f" "$O/$(basename "$f")"; done
echo "the example gives the expected output ($(ls "$D/expected" | wc -l) files)"
