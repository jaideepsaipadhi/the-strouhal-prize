#!/bin/bash
# 462: certificate-side pipeline (pre-integrator stages).  Given the frozen orbit + lift, produce every count/constant the
# monodromy certificate needs and a summary.  usage: cert_pipeline.sh ORBIT SIZE LIFT_FINE OUTDIR [B=14]
# Stages (each idempotent, logs in OUTDIR):  1 strain/gradient sups   2 near-field Galerkin count (b)   3 mid-field count
#   4 wall-shear embedding C_emb   5 Floquet scoping (multipliers, sketch)   -> OUTDIR/summary.txt
set -e
ORB=$1; SZ=$2; LF=$3; OUT=$4; B=${5:-14}; A=$(dirname $(readlink -f $0)); mkdir -p $OUT; cd $A
export ORB SIZE=$SZ GAL_WAKELIFT_FINE=$LF
# the counting scripts read the orbit from these env vars via w_s1.py; point their hard-coded defaults at this orbit:
sed -e "s#'/tmp/Lg6/orbit.npz'#os.environ['ORB']#; s#'6,10,128,10,G12:7,Z~40:48'#os.environ['SIZE']#; s#'/tmp/lift12p_fine.npz'#os.environ['GAL_WAKELIFT_FINE']#" stokes_gal2d.py > $OUT/_gal2d.py
sed -e "s#'/tmp/Lg6/orbit.npz'#os.environ['ORB']#; s#'6,10,128,10,G12:7,Z~40:48'#os.environ['SIZE']#; s#'/tmp/lift12p_fine.npz'#os.environ['GAL_WAKELIFT_FINE']#" midcount.py > $OUT/_mid.py
cp w_s1.py liftlib.py $OUT/ 2>/dev/null || true
( cd $OUT; rm -f /tmp/sgal_* /tmp/mid_*;
  echo "[2] near-field count b=$B"; python3 _gal2d.py $B 50 36 0.05 1.0 2>&1 | grep -v Warn | tail -1 | tee near.txt
  python3 _gal2d.py $B 50 36 0.05 1.2 2>&1 | grep -v Warn | tail -1 | tee -a near.txt
  echo "[3] mid-field count"; PSTEP=2 python3 _mid.py $B 97 3.0 2>&1 | grep -v Warn | tee mid.txt )
echo "[4] C_emb"; python3 cemb.py 20 160 0.95 | head -2 | tee $OUT/cemb.txt
echo "[5] Floquet scoping"; NEV=10 python3 floq.py $ORB $SZ $LF 2>&1 | grep -v "Warn\|sqnorm" | tail -11 > $OUT/floq.txt
{ echo "orbit $ORB size $SZ lift $LF b=$B"; cat $OUT/near.txt; tail -n +2 $OUT/mid.txt; cat $OUT/cemb.txt $OUT/floq.txt; } > $OUT/summary.txt
echo "summary -> $OUT/summary.txt"
