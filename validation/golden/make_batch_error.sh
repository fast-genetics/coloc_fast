#!/bin/sh
# Run from the repository root in the original container.
# Same 50 sites for both genes. A missing allele count stops only the first pair.
set -eu
mkdir -p tests/batch_error
cd tests/batch_error
printf 'region_id\tchr\tstart\tend\tsumstats\nlocus\t1\t101\t150\tgwas.tsv.gz\n' > loci.tsv
printf 'tissue\tpath\nsample\tqtl.tsv.gz\n' > datasets.tsv
awk 'BEGIN {
    OFS="\t"
    print "chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","n"
    for (i=1; i<=50; i++) print 1,100+i,"A","C",i/100,0.1,0.25,1024
}' | bgzip -c > gwas.tsv.gz
awk 'BEGIN {
    OFS="\t"
    print "molecular_trait_id","chromosome","position","ref","alt","maf","beta","se","an"
    for (i=1; i<=50; i++) {
        print "missing",1,100+i,"C","A",0.25,i/100,0.1,(i==1 ? "NA" : 512)
        print "complete",1,100+i,"C","A",0.25,i/100,0.1,512
    }
}' | bgzip -c > qtl.tsv.gz
tabix -f -S 1 -s 1 -b 2 -e 2 gwas.tsv.gz
tabix -f -S 1 -s 2 -b 3 -e 3 qtl.tsv.gz
Rscript ../../validation/public/stock_pipeline.R loci.tsv datasets.tsv stock.tsv 1 1 digest
# Omit only timing and read statistics.
awk -F '\t' 'BEGIN {OFS="\t"} NR==1 {for(i=1;i<=NF;i++) if($i=="cpu_s") cpu=i}
    $4!="read" {for(i=cpu;i<NF;i++) $i=$(i+1); NF--; print}' stock.tsv > expected.tsv
rm stock.tsv
