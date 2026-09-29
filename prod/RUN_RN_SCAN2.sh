#!/usr/bin/env bash
# CORRECTED domain scan: hold the WAKE RESOLUTION fixed while varying R_n.
#
# WHY THE FIRST SCAN WAS INVALID. The Oseen wake width scales like 1/sqrt(R_n) (measured sigma_theta =
# 0.06325, 0.04472, 0.03162 at R_n = 20, 40, 80 -- exact 1/sqrt(2) ratios), while the finest d_theta is
# set by M. So at fixed M=56 the points across the wake fell 7.58 -> 5.36 -> 3.79: the scan varied domain
# size and resolution TOGETHER. Symptoms: drag at Re=50 moved 1.418 -> 1.774, i.e. AWAY from the
# literature ~1.4 (a larger domain must not do that); the angular spectrum tail worsened (m=54:
# 5.1e-3 -> 1.4e-2); and the R_n=40 ladder lost the branch (overlaps 0.35-0.54, St wandering to the band
# edge), making its "all stable" result uninterpretable.
#
# FIX: points across wake ~ sigma_theta/d_theta ~ M/sqrt(R_n), so hold it fixed with M proportional to
# sqrt(R_n).  R_n=20 -> M=56 (7.58 pts) ; R_n=40 -> M=80 ; R_n=80 -> M=112.
# CHECK EVERY BLOCK: the "points across wake" line must stay ~7.5, and the drag at Re=50 must stay ~1.42.
# If drag drifts again, the comparison is still confounded and the result must not be believed.
set -euo pipefail
cd "$(dirname "$0")/prod"
export WMAP=0.7 SAVE_STEPS=1 FTOL=1e-8 PYTHONPATH="$PWD:${PYTHONPATH:-}"
E=6; J=12
for PAIR in "20 56" "40 80" "80 112"; do
  set -- $PAIR; RN=$1; M=$2
  echo "=== Stage A  R_n=$RN  M=$M  (target ~7.5 points across the wake) ==="
  python3 run_steady2.py $RN $E $J $M 50
  echo "=== Stage B ladder  R_n=$RN  M=$M ==="
  GLOB="steadyO_${RN}_${E}_${J}_${M}_Re*.npz" python3 track_hopf.py | tee "../ladder_Rn${RN}_M${M}.txt"
done
echo
echo "Now Re_c vs R_n is a CLEAN comparison. Climbing toward ~47 => short domain was the cause."
echo "Flat => the DtN itself is wrong, and the outer condition must be rebuilt before Stage C."
