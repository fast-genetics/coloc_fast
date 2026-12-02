#!/bin/bash
# coloc_fast susie on the pairs written by susie_prep.py: one start of the program per pair.
#   susie_fast_run.sh COLOC_FAST SUSIE_FAST INDIR OUTDIR [more options, e.g. --exact]
set -uo pipefail
C=$1; S=$2; IN=$3; OUT=$4; shift 4; mkdir -p "$OUT"
tail -n +2 "$IN/pairs.tsv" | while IFS=$'\t' read -r k region tissue gene type1 n1 n2 variants; do
  "$C" susie --d1 "$IN/$k/d1.tsv" --d2 "$IN/$k/d2.tsv" --ld "$IN/$k/ld.tsv" --type1 "$type1" --type2 quant --n1 "$n1" --n2 "$n2" \
    --seed 1 --susie-fast "$S" --out "$OUT/$k" "$@" > /dev/null 2> "$OUT/$k.stderr.txt"
done
