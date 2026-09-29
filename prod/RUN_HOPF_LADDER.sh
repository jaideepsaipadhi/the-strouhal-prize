#!/usr/bin/env bash
# Locate the DISCRETE Hopf point by tracking the Karman mode down in Re.
#
# Stage 1 costs one Stage A run per resolution and yields the ENTIRE Re ladder, because run_steady2's
# continuation schedule (Re = 2, 5, 10, 20, 30, 40, 50, Ret) already computes every rung and now saves it.
# Stage 2 is one eigensolve per rung, each shifted by the previous eigenvalue -- no spectrum scan, because
# the mode is identified analytically by St = Omega/pi in [0.10, 0.16].
#
# Two resolutions, because the growth rate is NOT resolution-converged (M=28 gives +0.0157 at Re=50,
# M=56 gives +0.048, while St moves only 0.1286 -> 0.1282). Re_c from a single M is not trustworthy.
set -euo pipefail
cd "$(dirname "$0")"
export WMAP=0.7 SAVE_STEPS=1 FTOL=1e-8
for M in 28 56; do
  case $M in 28) E=6 J=12;; 56) E=6 J=12;; esac
  echo "=== Stage A  M=$M  (saves Re = 2,5,10,20,30,40,50) ==="
  python3 run_steady2.py 20 $E $J $M 50
  echo "=== Stage B ladder  M=$M ==="
  GLOB="steadyO_20_${E}_${J}_${M}_Re*.npz" python3 track_hopf.py | tee "ladder_M${M}.txt"
done
echo
echo "Compare Re_c between M=28 and M=56. If they differ by more than ~1, the discrete Hopf point is"
echo "not resolved and Stage C must not be anchored to either."
