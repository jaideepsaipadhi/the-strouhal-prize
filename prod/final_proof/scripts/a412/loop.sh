#!/bin/bash
# coupled Schwarz loop: couple.py (W + BS -> g_ext) then gal with relaxed g.  usage: loop.sh START_ROUND NROUNDS THETA
A=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412; G=/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal
r=$1; n=$2; th=$3
for ((i=r; i<r+n; i++)); do
  prev=$((i-1))
  python3 $A/couple.py /tmp/cpg$prev/orbit.npz 12,10,48,10 /tmp/cp$i /tmp/cp$prev/w.npz > /tmp/cp$i.log 2>&1 || { echo "couple $i failed"; exit 1; }
  python3 -c "
import numpy as np
a=dict(np.load('/tmp/cpg$prev/g_used.npz')) if __import__('os').path.exists('/tmp/cpg$prev/g_used.npz') else dict(np.load('/tmp/cp$prev/g.npz'))
b=dict(np.load('/tmp/cp$i/g.npz')); K=10
d=max(abs(b['gA']-a['gA']).max(), abs(b['gB']-a['gB']).max())
M=a['gA'].shape[1]//2; m=np.arange(-M,M+1); tap=np.clip((40-abs(m))/8,0,1)
for key in ['gA','gB']: b[key]=a[key]+$th*(b[key]-a[key])*tap[None,:]
import os; os.makedirs('/tmp/cpg$i',exist_ok=True); np.savez('/tmp/cpg$i/g_used.npz',**b); print('round $i: |g_ext - g_prev| = %.3e'%d)"
  cd $G; rm -f /tmp/cpg$i/orbit.npz*
  GAL_BC_G=/tmp/cpg$i/g_used.npz GAL_RE=50 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_R=100 GAL_BC_M0=DTN python3 gal_newton.py --seed /tmp/cpg$prev/orbit.npz --size 12,10,48,10 --out /tmp/cpg$i/orbit.npz --threads 2 --memcap 7.5 --max-hours 1.5 > /tmp/cpg$i/newton.log 2>&1
  echo "round $i: $(grep -E '^\[Re=50' /tmp/cpg$i/newton.log | tail -1 | sed -E 's/.*\|R\|=([^ ]*).*Om=([^ ]*) St=([^ ]*) Cd=([^ ]*).*/R=\1 Om=\2 St=\3 Cd=\4/')"
  python3 -c "import re,sys; l=[x for x in open('/tmp/cpg$i/newton.log') if x.startswith('[Re=50')]; r=float(re.search(r'\|R\|=([^ ]+)',l[-1]).group(1)); sys.exit(0 if r<1e-8 else 1)" || { echo "gal $i not converged"; exit 1; }
done
