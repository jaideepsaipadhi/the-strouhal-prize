#!/bin/bash
# 142: full certified kernel table on the pod (<= 32 cores, ~2-4 GB total).  Run from final_proof/scripts:
#   bash ka_pod.sh [Om]          (default Om = 0.436271)
# 1) half-plane Plancherel Q_k, P_k for k = 1..1100 (arb; 32 chunks)  2) node cell sums  3) table
set -e
OM=${1:-0.436271}
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p ka_out
# (1) Plancherel in 32 chunks
python3 - "$OM" <<'EOF'
import sys, json, os
from multiprocessing import Pool
OM = float(sys.argv[1])
sys.argv = ['ka_planch.py', str(OM), '1']
import ka_planch as KP
from flint import arb
def one(k):
    P2, tP = KP.integ(k, 'P'); X, tX = KP.integ(k, 'X')
    P2u = P2 + tP; Xb = X + arb(0, tX.upper())
    Pe2 = (P2u + Xb)/2; Po2 = (P2u - Xb)/2
    Q2 = P2u/2 + (Pe2*arb(Po2.upper())).sqrt()
    return k, dict(P=float(P2u.sqrt().upper()), Q=float(Q2.sqrt().upper()), X_over_P2=float((Xb/P2u).mid()))
with Pool(32) as p:
    out = dict(p.map(one, range(1, 1101), chunksize=8))
json.dump(dict(Om=OM, table={str(k): v for k, v in sorted(out.items())}), open('ka_planch.json', 'w'), indent=0)
print('planch done')
EOF
# (2) nodes (k-grid ratio ~1.1; staircase between nodes is rigorous by monotonicity in k)
NODES="0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 16 18 20 22 24 27 30 33 36 40 44 48 53 58 64 70 77 85 93 102 112 123 135 148 163 179 197 217 239 263 289 318 350 385 423 465 512 563 619 681 749 824 906 997 1097"
echo $NODES | tr ' ' '\n' | xargs -P 32 -I{} sh -c "python3 ka_kernel.py {} $OM > ka_out/ka_k{}.log 2>&1 && echo node {} done"
# (3) table
python3 ka_table.py 1100 | tee ka_table.log
