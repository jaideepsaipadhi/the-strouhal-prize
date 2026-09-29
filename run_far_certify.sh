#!/bin/sh
# Far-zone periodic-sector certification (arb). ~2-3 h per mode on one core; run modes in parallel.
# Requires: python3, numpy, scipy, python-flint  (pip install numpy scipy python-flint)
for N in 1 2 3; do python3 arb_osc.py $N > arb_osc_n$N.log 2>&1 & done; wait
for N in 1 2 3; do XI=0.2 ARB=1 python3 fz_osc.py 43 $N 1e14; XI=0.2 ARB=1 MODE=gen python3 fz_osc.py 43 $N 1e14; done
