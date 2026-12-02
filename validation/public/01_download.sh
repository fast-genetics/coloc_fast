#!/bin/bash
# Download the public inputs of the campaign (about 15 GB), each table with its tabix index:
#   GTEx v8 gene-expression eQTL summary statistics of three tissues, eQTL Catalogue (GRCh38):
#     subcutaneous adipose (QTD000116), liver (QTD000266), whole blood (QTD000356)
#   four GWAS from the GWAS Catalog, harmonised to GRCh38: coronary artery disease (Aragam
#     2022, GCST90132314) and LDL cholesterol, triglycerides and total cholesterol (Graham
#     2021, GCST90239658, GCST90239664, GCST90239676)
# Usage: 01_download.sh <target dir>     (writes <target dir>/loci.tsv and datasets.tsv for the batch command)
set -euo pipefail
T=$1; mkdir -p "$T/gtex" "$T/gwas"
EQ=http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015
GW=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
get () { [ -s "$2" ] || curl -sSL --retry 5 -C - -o "$2" "$1"; }
for id in QTD000116 QTD000266 QTD000356; do for e in "" .tbi; do get "$EQ/$id/$id.all.tsv.gz$e" "$T/gtex/$id.all.tsv.gz$e"; done; done
for g in GCST90132001-GCST90133000/GCST90132314 GCST90239001-GCST90240000/GCST90239658 GCST90239001-GCST90240000/GCST90239664 GCST90239001-GCST90240000/GCST90239676; do
  id=${g#*/}; for e in "" .tbi; do get "$GW/$g/harmonised/$id.h.tsv.gz$e" "$T/gwas/$id.h.tsv.gz$e"; done
done
printf 'tissue\tpath\nadipose_subcutaneous\t%s\nliver\t%s\nblood\t%s\n' "$T/gtex/QTD000116.all.tsv.gz" "$T/gtex/QTD000266.all.tsv.gz" "$T/gtex/QTD000356.all.tsv.gz" > "$T/datasets.tsv"
# the loci: validation/public/loci.tsv names the tables by file name; put the directory in front
awk -F'\t' -v d="$T/gwas/" 'BEGIN { OFS = "\t" } NR == 1 { print; next } { $5 = d $5; print }' "$(dirname "$0")/loci.tsv" > "$T/loci.tsv"
echo "tables in $T/gtex and $T/gwas; lists: $T/loci.tsv ($(($(wc -l < "$T/loci.tsv") - 1)) loci), $T/datasets.tsv"
