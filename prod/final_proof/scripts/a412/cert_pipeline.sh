#!/bin/bash
# 462/463: certificate-side pipeline (pre-integrator stages).  usage: cert_pipeline.sh ORBIT SIZE LIFT_FINE OUTDIR [B=14]
# Stages: near-field Galerkin count (margins 1, 1.2) | mid-field Galerkin count | C_emb | Floquet scoping -> OUTDIR/summary.txt
ORB=$1; SZ=$2; LF=$3; OUT=$4; B=${5:-14}; A=$(dirname $(readlink -f $0)); mkdir -p $OUT; cd $A
export ORB SIZE=$SZ GAL_WAKELIFT_FINE=$LF CACHEDIR=$OUT
run() { echo "== $1"; shift; "$@" > $OUT/_tmp.txt 2>&1; grep -v "Warn\|sqnorm" $OUT/_tmp.txt | tail -${TAILN:-3}; }
{ run "near field b=$B margin 1"   python3 stokes_gal2d.py $B 50 36 0.05 1.0
  run "near field b=$B margin 1.2" python3 stokes_gal2d.py $B 50 36 0.05 1.2
  TAILN=1 run "orbit strain envelope (465)" python3 orbit_sups.py $B 2048 128 512
  TAILN=4 SUPS=$OUT/sups_$B.npz run "near field certified-route count (464)" python3 cert_near.py 0.2 0.05 1040
  TAILN=4 run "mid field continuous-time slow rank (466)" python3 midharm.py $B 97 3.0 256 "36 40 48"
  TAILN=6 run "C_emb (s=0.95, N=160)"      python3 cemb.py 20 160 0.95
  TAILN=11 NEV=10 run "Floquet scoping" python3 floq.py $ORB $SZ $LF
} | tee $OUT/summary.txt
echo "summary -> $OUT/summary.txt"
