#!/usr/bin/env bash
# Is the discrete Re_c ~ 24 an artefact of the SHORT DOMAIN?
#
# R_n = 20 is 10 diameters. Global wake modes normally need 50-100. Drag (1.4178 vs literature ~1.4)
# and Strouhal (0.128-0.144, in band) are both excellent at M=56, so the base state and the mode are
# right; only the GROWTH is wrong (Re_c 24 vs 47, slope 0.0015 vs 0.0035). Frequency and drag are
# insensitive to the far field; global-mode growth rates are not. So vary R_n, hold M fixed.
#
# If Re_c climbs toward ~47 as R_n grows, the short domain is the cause and the fix is a bigger box.
# If Re_c is flat in R_n, the domain is exonerated and the DtN itself is wrong -- a much harder problem.
set -euo pipefail
cd "$(dirname "$0")"
export WMAP=0.7 SAVE_STEPS=1 FTOL=1e-8 PYTHONPATH="$PWD:${PYTHONPATH:-}"
M=56; E=6; J=12
for RN in 20 40 80; do
  echo "=== Stage A  R_n=$RN  M=$M ==="
  python3 run_steady2.py $RN $E $J $M 50
  echo "=== Stage B ladder  R_n=$RN ==="
  GLOB="steadyO_${RN}_${E}_${J}_${M}_Re*.npz" python3 track_hopf.py | tee "../ladder_Rn${RN}.txt"
done
echo
echo "Re_c vs R_n is the answer. Also watch the drag at Re=50: it should STAY ~1.42 (it is already"
echo "right), so any drift there means the larger domain broke something else."
