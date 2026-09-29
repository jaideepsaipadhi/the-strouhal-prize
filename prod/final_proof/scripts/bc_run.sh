#!/bin/bash
# doc 123 sweep: Newton-polish the Re=65 orbit at small sizes (exact coupled PC), then bc_svd on each.
# usage: bash bc_run.sh SEED.npz SIZE [SIZE ...]    (outputs /root/cyl/dnsval/bc/o_<size>.{npz,log,json})
cd "$(dirname "$0")/gal"
export GAL_RE=65 GAL_PC_CAP_GB=5 GAL_PC_MODE=${GAL_PC_MODE:-coupled} OPENBLAS_NUM_THREADS=2
D=/root/cyl/dnsval/bc; seed=$1; shift
for s in "$@"; do
  t=${s//,/_}
  [ -f $D/o_$t.npz ] || python3 gal_newton.py --seed $seed --size $s --out $D/o_$t.npz --maxit 25 --tol 1e-9 \
      --memcap 7 --threads 2 --max-step-rel 0.5 --pc-max-age 50 > $D/o_$t.log 2>&1
  [ -n "$NOSVD" ] || (cd ..; python3 bc_svd.py $D/o_$t.npz $s --out $D/o_$t.json > $D/o_$t.svd.log 2>&1)
done
