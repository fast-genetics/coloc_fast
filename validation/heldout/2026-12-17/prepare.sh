#!/bin/sh
set -eu
mkdir -p work
curl -fLsS https://raw.githubusercontent.com/fast-genetics/skills/2591958169ec48389640c8b228c36de8657770cd/plugins/fast-genetics/skills/port-tool/references/simulate.py -o work/simulate.py
curl -fLsS https://raw.githubusercontent.com/cran/MendelianRandomization/2e6f8aa6db24adc8a990448da898aba0f7819ca6/R/1Data.R -o work/1Data.R
echo '69a39ed6df94f55ff1e2f4f509851584ffcada9a1ef8e6299018c2b992d8d9b3  work/1Data.R
698c9acb1757472b83fa4b7812b90bfa4196ebb4fa88fd0420f860958fc3c204  work/simulate.py' | sha256sum -c -
OPENBLAS_NUM_THREADS=1 python3 work/simulate.py --seed 73129 --n 1624 --m 1024 --k 3 --fst .012 --ld .955 --traits 2 --causal 7 --out work/sim
python3 generate.py
