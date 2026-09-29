#!/bin/bash
# doc 123: serial analysis queue (after bc_run.sh Newton): equilibrated bc_svd per size, then bc_full at 16,10,48,{8,16}
cd "$(dirname "$0")"; export GAL_RE=65 OPENBLAS_NUM_THREADS=2; D=/root/cyl/dnsval/bc
for s in "$@"; do t=${s//,/_}
  while [ ! -f $D/o_$t.npz ] || pgrep -f "size $s " > /dev/null || pgrep -f "bc_svd.py" > /dev/null; do sleep 20; done
  [ -f $D/o_$t.eq.json ] && grep -q core012 $D/o_$t.eq.json || python3 bc_svd.py $D/o_$t.npz $s --equil --noA --out $D/o_$t.eq.json > $D/o_$t.eq.log 2>&1
done
while pgrep -f "gal_newton.py" > /dev/null; do sleep 20; done
[ -f $D/full_k8.npz ] || python3 bc_full.py /root/cyl/dnsval/pol_k8.npz $D/full_k8.npz > $D/full_k8.log 2>&1
[ -f $D/full_k16.npz ] || python3 bc_full.py /root/cyl/dnsval/pol_k16.npz $D/full_k16.npz > $D/full_k16.log 2>&1
