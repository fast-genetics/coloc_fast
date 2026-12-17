#!/bin/sh
set -eu
export LC_ALL=C.UTF-8 OMP_NUM_THREADS=1
for i in 0 1; do
  bgzip -c work/inputs/batch$i.tsv > work/inputs/batch$i.tsv.gz
done
tabix -f -S 1 -s 1 -b 2 -e 2 work/inputs/batch0.tsv.gz
tabix -f -S 1 -s 2 -b 3 -e 3 work/inputs/batch1.tsv.gz
Rscript reference.R work/check1 repeat
Rscript reference.R work/check2 repeat
diff -r work/check1 work/check2
Rscript reference.R work/expected
