#!/bin/bash
# rerun286.sh -- doc 286: mechanical band-D rerun on a new (R0 = 300) orbit's per-cell weights.
# usage: rerun286.sh GSJ USJ ORB OUTDIR      (all paths absolute)
#   GSJ  per-cell |grad U| sups   (json: cells[{r0, r1, Gfull, Gsym}], r in [1, 100])     <- gs_sup.py on the orbit
#   USJ  per-cell |U| sups        (json: cells[{r0, r1, Uinf_G}],      r in [1, 100])     <- usup209.py on the orbit
#   ORB  orbit constants          (json: {Uinf, gf, gsym, L1, L1p, OM, FARG, FARU})       <- usup209 / gs_sup / 154 I_Omega
#        OM = Omega_lo; FARG/FARU = r > 100 sups (stand-ins until the far field is certified)
# Under Lemma 286.1 (PAIR=sym) N_g is NOT needed: no (H-mono), no arb244 N_g, no k275 N_g.
# Weight-dependent inputs: m = 0 N_U cover (k259), m >= 1 N_U cells (lift275); T/K via ORB.  N0, N1 are weight-free (OM only).
set -euo pipefail
GSJ=$1; USJ=$2; ORB=$3; O=$4; mkdir -p "$O"
S=$(cd "$(dirname "$0")/.." && pwd); cd "$S"; export OMP_NUM_THREADS=1 CUT=5
j() { python3 -c "import json,sys; print(json.load(open('$ORB'))['$1'])"; }
OM=$(j OM); FARG=$(j FARG); FARU=$(j FARU)
W="OM=$OM GSJ=$GSJ USJ=$USJ FARG=$FARG FARU=$FARU"
# 0. sanity: c_ref for k259 must dominate the cover cU (else the rank-one Weyl step is used -- still valid, slightly looser)
# 1. m = 0 N_U k-uniform cover (doc 259 joint covariance), ~1 min each
env $W LAY=ext  NB=100 ND=100 python3 k259.py 3.12  > "$O/k259_ext.txt"  &
env $W LAY=core NB=100 ND=100 python3 k259.py 3.125 > "$O/k259_core.txt" &
# 2. m >= 1 k-continuum cells (lift275 = Lemma 245.1/245.2 on arb238q), 3-5 min each
KS="120 125 130 135 140 145 150 155 160 200 240 300 480 960 1920 3840 7680"
env $W LAY=ext  WS=file python3 lift275.py $KS > "$O/cell_ext_D.txt"  &
env $W LAY=core WS=file python3 lift275.py $KS > "$O/cell_core_D.txt" &
# 3. N0 (weight-free): only depends on OM; rerun arb244 inf + k275 when OM != 0.4355
if [ "$OM" != "0.4355" ]; then
  for L in core ext; do env $W LAY=$L NG=200 python3 arb244.py inf > "$O/arb244_${L}_inf.txt" & done; wait
  N0C=$(grep -o 'N0<=[0-9.]*' "$O/arb244_core_inf.txt" | cut -d= -f2); N0E=$(grep -o 'N0<=[0-9.]*' "$O/arb244_ext_inf.txt" | cut -d= -f2)
  env $W LAY=core NINF_N0=$N0C NINF_NG=0 python3 k275.py 120 > "$O/k275_core.txt" &
  env $W LAY=ext  NINF_N0=$N0E NINF_NG=0 python3 k275.py 120 > "$O/k275_ext.txt" &
  echo "!! OM changed: read the k-uniform N0 from $O/k275_{core,ext}.txt and pass DN0_CORE/DN0_EXT by hand (also y_S: 258 grids use Omega_lo)"
fi
wait
grep -h "max cover cU" "$O"/k259_*.txt
# 4. band
DN0C=${DN0_CORE:-4.23613}; DN0E=${DN0_EXT:-4.95468}
ORB=$ORB DDIR=1 DN0_CORE=$DN0C DN0_EXT=$DN0E DNU_CORE="$O/k259_core.txt" DNU_EXT="$O/k259_ext.txt" D245C="$O" D275C="$O" \
  ARB=1 CERT=1 PAIR=sym python3 a286/bound286.py D $(seq 120 160) | tee "$O/b286_D.txt"
# pass criterion: x.y <= 2.0 at K = 120 (then all K >= 120: every hat entering x.y is nonincreasing, T/K decreasing)
