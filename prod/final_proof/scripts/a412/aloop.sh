#!/bin/bash
# Anderson-accelerated coupled loop. usage: aloop.sh START N THETA MHIST
A=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412; G=/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal
r=$1; n=$2; th=$3; mh=$4
for ((i=r; i<r+n; i++)); do
  prev=$((i-1))
  python3 $A/couple.py /tmp/cpg$prev/orbit.npz 12,10,48,10 /tmp/cp$i /tmp/cp$prev/w.npz > /tmp/cp$i.log 2>&1 || { echo "couple $i failed"; exit 1; }
  mkdir -p /tmp/cpg$i
  pairs=""; for ((j=i-mh-1; j<=i-1; j++)); do [ -f /tmp/cpg$j/g_used.npz ] && [ -f /tmp/cp$((j+1))/g.npz ] && pairs="$pairs /tmp/cpg$j/g_used.npz /tmp/cp$((j+1))/g.npz"; done
  python3 $A/anderson.py /tmp/cpg$i/g_used.npz $th $mh $pairs | sed "s/^/round $i: /"
  cd $G; rm -f /tmp/cpg$i/orbit.npz*
  GAL_BC_G=/tmp/cpg$i/g_used.npz GAL_RE=50 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_R=100 GAL_BC_M0=DTN python3 gal_newton.py --seed /tmp/cpg$prev/orbit.npz --size 12,10,48,10 --out /tmp/cpg$i/orbit.npz --threads 2 --memcap 7.5 --max-hours 1.5 > /tmp/cpg$i/newton.log 2>&1
  echo "round $i: $(grep -E '^\[Re=50' /tmp/cpg$i/newton.log | tail -1 | sed -E 's/.*\|R\|=([^ ]*).*Om=([^ ]*) St=([^ ]*) Cd=([^ ]*).*/R=\1 Om=\2 St=\3 Cd=\4/') its=$(grep -cE '^\[Re=50' /tmp/cpg$i/newton.log)"
done
