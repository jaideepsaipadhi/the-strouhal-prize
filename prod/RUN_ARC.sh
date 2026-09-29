#!/bin/bash
# PSEUDO-ARCLENGTH CONTINUATION of the periodic orbit in (orbit, Re).
#
#   ./RUN_ARC.sh <steady.npz> <hopf.npz> <K> <amp> <seed_orbit.npz|-> <ds> <nsteps>
#
# Step 0 is an ARCCHECK: the tangent must make |F| fall like h^2 and the bordered solve must be exact.
# If that fails, STOP -- every step after it is meaningless.
#
# Each subsequent step reuses the previous step's saved orbit AND its stored tangent, so the branch
# direction is inherited and the walk cannot reverse. A step that does not converge is retried with ds
# halved (three times) before the run gives up; that is the correct response to a fold getting close,
# because near a fold the tangent turns fastest per unit arclength.
set -u
cd "$(dirname "$0")"
ST=$1; HF=$2; K=$3; AMP=$4; SEED=$5; DS=$6; N=$7
export NFSEED=${NFSEED:-1} FTOL=${FTOL:-1e-8} MAXIT=${MAXIT:-25}

run () { # run <seedfile-or-empty> <ds> <extra env>
  if [ -n "$1" ]; then export ORBSEED="$1"; else unset ORBSEED; fi
  ARC="$2" $3 python3 run_orbit.py "$ST" "$HF" "$K" "$AMP"
}

echo "=== ARCCHECK (tangent + bordered solve) ==="
if [ "$SEED" != "-" ]; then export ORBSEED="$SEED"; fi
ARC="$DS" ARCCHECK=1 python3 run_orbit.py "$ST" "$HF" "$K" "$AMP" || { echo "ARCCHECK FAILED -- stopping"; exit 1; }

cur="$SEED"; [ "$cur" = "-" ] && cur=""
ds=$DS
for i in $(seq 1 "$N"); do
  echo; echo "=== arclength step $i/$N   ds=$ds   seed=${cur:-<hopf>} ==="
  ok=0
  for try in 1 2 3 4; do
    if run "$cur" "$ds" ""; then ok=1; break; fi
    ds=$(python3 -c "print($ds/2)")
    echo "  step failed -- retrying with ds=$ds"
  done
  [ "$ok" = 1 ] || { echo "ARC: step $i failed at ds=$ds -- stopping"; exit 1; }
  cur=$(ls -t arc_*.npz | head -1)
  python3 - "$cur" <<'PY'
import numpy as np, sys
z = np.load(sys.argv[1])
print('  -> %s : Re=%.6f  Omega=%.6f  St=%.6f  drag=%.6f  |F|=%.2e  dRe/ds=%+.6f'
      % (sys.argv[1], float(z['Re']), float(z['Omega']), float(z['Omega'])/np.pi,
         float(z['drag']), float(z['resid']), float(z['tan_Re'])))
if abs(float(z['tan_Re'])) < 0.05:
    print('  *** dRe/ds is small: a FOLD is near. This is the Stage C anchor if the branch is subcritical.')
PY
done
echo; echo "=== branch ==="; ls -t arc_*.npz | tac
