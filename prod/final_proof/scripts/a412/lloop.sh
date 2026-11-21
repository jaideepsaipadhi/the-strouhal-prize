#!/bin/bash
# 444: coupled loop with a FIXED wake lift.  usage: lloop.sh START N THETA MHIST   (env LIFT=lift.npz, SZ, P=prefix)
A=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412; G=/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal
r=$1; n=$2; th=$3; mh=$4; P=${P:-/tmp/L}; SZ=${SZ:-6,10,128,10,G12:7,Z~40:48}; LF=${LIFT%.npz}_fine.npz
for ((i=r; i<r+n; i++)); do
  prev=$((i-1))
  GAL_WAKELIFT_FINE=$LF ND=20 NDL=20 NE=40 python3 $A/couple.py ${P}g$prev/orbit.npz $SZ ${P}w$i ${P}w$prev/w.npz > ${P}w$i.log 2>&1 || { echo "couple $i failed"; exit 1; }
  mkdir -p ${P}g$i
  pairs=""; for ((j=i-mh-1; j<=i-1; j++)); do [ -f ${P}g$j/g_used.npz ] && [ -f ${P}w$((j+1))/g.npz ] && pairs="$pairs ${P}g$j/g_used.npz ${P}w$((j+1))/g.npz"; done
  TAP=200 python3 $A/anderson.py ${P}g$i/g_used.npz $th $mh $pairs | sed "s/^/round $i: /"
  cd $G; rm -f ${P}g$i/orbit.npz*
  GAL_WAKELIFT=$LIFT GAL_BC_G=${P}g$i/g_used.npz GAL_RE=50 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_R=100 GAL_BC_M0=DTN python3 gal_newton.py --seed ${P}g$prev/orbit.npz --size $SZ --out ${P}g$i/orbit.npz --threads 2 --memcap 7.6 --max-hours 2 --tol ${TOL:-1e-7} > ${P}g$i/newton.log 2>&1
  echo "round $i: $(grep -E '^\[Re=50' ${P}g$i/newton.log | tail -1 | sed -E 's/.*\|R\|=([^ ]*).*Om=([^ ]*) St=([^ ]*) Cd=([^ ]*).*/R=\1 Om=\2 St=\3 Cd=\4/')"
done
