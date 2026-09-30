#!/bin/bash
# doc 216 POD sweep (float pieces of Lemma 216 on the full band): log K-grid ratio 1.01, 120 <= K <= 5e5.
# Phase 0 (once, local OK): arb216_m0.py grid (rigorous y_S m=0) -> $SD216/ys_arb_grid.json   [already done for this grid; PREC=640 safe]
# Phase 1: win216.py core/ext per K (hx = min(1e-3, delta/6)); m>=1 windows are k-independent (mc120/me120.json, winm216.py).
# Phase 2: bound216.py per K (mode sweeps to m0(K), analytic large-m tail) -> $SD216/bound216_rows_*.json ; then collect.
# run:  cd /root/cyl/prod/final_proof/scripts && SD216=$PWD/pod216_out OMP_NUM_THREADS=1 bash pod216.sh 120
P=${1:-120}; export SD216=${SD216:-$PWD/pod216_out}; mkdir -p $SD216
[ -f $SD216/ys_arb_grid.json ] || cp /tmp/claude-0/-home-claude/2a4c636d-049d-5764-a7fd-b24786910b13/scratchpad/d216/{ys_arb_grid,mc120,me120}.json $SD216/ 2>/dev/null
[ -f $SD216/mc120.json ] || { python3 winm216.py 1e-3 120 core > $SD216/mc120.json; python3 winm216.py 1e-3 120 ext > $SD216/me120.json; }
python3 - <<'PY' > $SD216/jobs.txt
import numpy as np
nu=2/65; Om=0.4365431628; K=120.0
while K<=5e5:
    d=np.sqrt(nu/(Om*K)); print(f"{int(round(K))} {min(1e-3,d/6):.3e}"); K*=1.01
PY
awk '{print $1, $2, "core"; print $1, $2, "ext"}' $SD216/jobs.txt | xargs -P $P -L 1 bash -c 'k=$0; hx=$1; w=$2; c=${w:0:1}; python3 win216.py $hx $k $w > $SD216/$c$k.json 2>/dev/null'
awk '{print $1}' $SD216/jobs.txt | xargs -P $P -I{} bash -c 'python3 bound216.py 0.165 {} > $SD216/b{}.txt 2>&1'
cat $SD216/b*.txt | grep '^K=' | sort -t= -k2 -n > $SD216/SUMMARY.txt; echo DONE; wc -l $SD216/SUMMARY.txt
