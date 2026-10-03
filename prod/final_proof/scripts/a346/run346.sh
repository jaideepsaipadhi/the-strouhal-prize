#!/bin/bash
# 346 joint-operator sweep (from scripts/). Uses the 343 r280 pipeline solution (CN 0.146 Jacobian; CN env rescales O16 = c_N row).
cd "$(dirname "$0")/.."
T=$PWD/a343/trace343_r280.json; SOL=a343/sol329_K3_N64_H0.25_Q0_eta_r280.npz
for nc in 80 160 240 320; do
  for cn in 0.146 0.544; do
    CN=$cn TAGX=_cn$cn NC=$nc TRACE_JSON=$T OMP_NUM_THREADS=1 python3 a346/joint346.py $SOL 2>&1 | grep "346 joint"
  done
done
