#!/bin/bash
# Anderson-accelerated coupled loop. usage: aloop.sh START N THETA MHIST
A=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412; G=/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal
SZ=${SZ:-12,10,128,10,Z~40:48}
r=$1; n=$2; th=$3; mh=$4
for ((i=r; i<r+n; i++)); do
  prev=$((i-1))
  python3 $A/couple.py /tmp/hg$prev/orbit.npz $SZ /tmp/h$i /tmp/h$prev/w.npz > /tmp/h$i.log 2>&1 || { echo "couple $i failed"; exit 1; }
  mkdir -p /tmp/hg$i
  pairs=""; for ((j=i-mh-1; j<=i-1; j++)); do [ -f /tmp/hg$j/g_used.npz ] && [ -f /tmp/h$((j+1))/g.npz ] && pairs="$pairs /tmp/hg$j/g_used.npz /tmp/h$((j+1))/g.npz"; done
  python3 $A/anderson.py /tmp/hg$i/g_used.npz $th $mh $pairs | sed "s/^/round $i: /"
  cd $G; rm -f /tmp/hg$i/orbit.npz*
  GAL_BC_G=/tmp/hg$i/g_used.npz GAL_RE=50 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_R=100 GAL_BC_M0=DTN python3 gal_newton.py --seed /tmp/hg$prev/orbit.npz --size $SZ --out /tmp/hg$i/orbit.npz --threads 2 --memcap 7.5 --max-hours 1.5 > /tmp/hg$i/newton.log 2>&1
  echo "round $i: $(grep -E '^\[Re=50' /tmp/hg$i/newton.log | tail -1 | sed -E 's/.*\|R\|=([^ ]*).*Om=([^ ]*) St=([^ ]*) Cd=([^ ]*).*/R=\1 Om=\2 St=\3 Cd=\4/') its=$(grep -cE '^\[Re=50' /tmp/hg$i/newton.log)"
done
