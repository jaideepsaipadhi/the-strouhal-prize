#!/bin/bash
# doc 259 POD: arb259 tight N_U on the 838-point pod226 k-grid (core + ext), incl. k in [1e3, 2e3] (Bessel precision escalation).
# usage: P=120 bash pod259.sh
set -e; cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 CUT=5 NB=100 ND=100; P=${P:-120}; OUT=${OUT:-pod259_out}; mkdir -p $OUT
python3 -c "import numpy as np; k=120.0
while k<4.97e5: print(f'{k:.6g}'); k*=1.01" > $OUT/kgrid.txt
for L in core ext; do
  xargs -P $P -I{} sh -c "LAY=$L python3 arb259.py {} > $OUT/${L}_{}.txt 2>&1" < $OUT/kgrid.txt
  cat $OUT/${L}_*.txt | grep '^k=' | sort -t= -k2 -g > $OUT/${L}.txt
  echo "$L: $(wc -l < $OUT/${L}.txt) k's; max NU: $(grep -o 'NU<=\[[0-9.]*' $OUT/${L}.txt | tr -d 'NU<=[' | sort -g | tail -1)"
done
# pass: 838 lines each, no Traceback, max NU <= k259 cover (core 3.9097, ext 6.4832)
