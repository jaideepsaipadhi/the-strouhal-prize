#!/bin/bash
# pod225.sh -- doc 225 POD sweep. Usage: cd scripts && D225=$PWD/pod225_out P=120 bash pod225.sh
# Set WSETS to the production weight files first (s2_k16 / R200 per-cell JSON when they exist), e.g.
#   export WSETS="gs_sup_R200.json|usup_R200_1_100.json|0.089|1.43"
# (a) m >= 1, EVERY integer m <= MCAP (core 220, ext 440), k on a ratio-1.1 grid 120 .. ~2000 (ring-resolved hx)  -> sup_{k>=K} sqrt(K/k) N(k,m)
# (b) m = 0 (0F), core+ext, k on a ratio-1.001 grid 119.5 .. 4.97e5 (hx = min(1e-3, delta/6))     -> Lemma K covering
# (c) arb y_S (m = 0), k_eff on a ratio-1.001 grid 119.5 .. 4.97e5 (PREC 640)                       -> Lemma K covering
set -e; export OMP_NUM_THREADS=1; mkdir -p $D225; P=${P:-120}
KA=$(python3 -c "print(' '.join('%.4f'%(120*1.1**j) for j in range(30)))")   # m>=1 ring-resolved FD only feasible to k ~ 2000
KB=$(python3 -c "print(' '.join('%.4f'%(119.5*1.001**j) for j in range(8340)))")
hx() { python3 -c "import math;print(min(1e-3, math.sqrt((2/65)/(0.4355*$1))/6))"; }            # wall-resolved (0F)
hxr() { python3 -c "import math;print(min(1e-3, math.sqrt((2/65)/(0.4355*$1))/(6*$2)))"; }   # ring-resolved (m>=1): r_S = 50 core, 24 ext
jobs_a() { for k in $KA; do
  for c in $(seq 1 20 220); do echo "python3 midk225.py $(hxr $k 50) $(seq -s, $c $((c+19))) $k > $D225/a_core_${k}_$c.txt"; done
  for c in $(seq 1 20 440); do echo "R=1000 RCP=20 RC=24 python3 midk225.py $(hxr $k 24) $(seq -s, $c $((c+19))) $k > $D225/a_ext_${k}_$c.txt"; done; done; }
jobs_b() { for k in $KB; do
  echo "python3 midk225.py $(hx $k) 0F $k > $D225/b_core_$k.txt"
  echo "R=1000 RCP=20 RC=24 python3 midk225.py $(hx $k) 0F $k > $D225/b_ext_$k.txt"; done; }
jobs_c() { echo "$KB" | tr ' ' '\n' | split -l 100 - $D225/cK_; for f in $D225/cK_*; do echo "PREC=640 python3 arb216_m0.py \$(cat $f) > $f.out"; done; }
{ jobs_a; jobs_b; jobs_c; } | xargs -P $P -I{} sh -c "{}"
cat $D225/a_*.txt > $D225/A_all.txt; cat $D225/b_*.txt > $D225/B_all.txt; cat $D225/cK_*.out > $D225/C_all.txt
echo "done: A_all (m>=1), B_all (0F), C_all (arb y_S). Check with the Lemma K cell bounds of doc 225 sec 3 (cover225 formulas)."
