#!/bin/bash
# 908: two cheap coupling cycles: closure data -> coarse polish (g1) -> outer solve with 11 harmonics
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; W=/tmp/w908; . /tmp/env903.sh; O="env RMAX=1e7 PD=7 NQ=6 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2"; P="env -u SPEC -u B894 -u GAL_BC_G -u RED_WIN -u RED_WOUT -u PCLEAN"
prev=h3; gprev=gin_h2
for n in h4 h5; do
 [ -f $W/gin_$prev.npz ] || $O python3 newg.py $prev $W/trace_$prev.npz $W/$gprev.npz $W/gin_$prev.npz > $W/newg_$prev.log 2>&1
 [ -f $W/orbit_$n.npz ] || $P python3 polish.py $W/orbit_$prev.npz $W/gin_$prev.npz $W/orbit_$n.npz > $W/polish_$n.log 2>&1
 [ -f $W/trace_$n.npz ] || ORB=$W/orbit_$n.npz python3 traces.py $W/trace_$n.npz > $W/tr_$n.log 2>&1
 grep -q ALLDONE $W/base_$n.log 2>/dev/null || $O python3 base2.py 11 48 1.0 $n $W/trace_$n.npz $prev 2 > $W/base_$n.log 2>&1
 gprev=gin_$prev; prev=$n
done
python3 ring.py $W/orbit_h5.npz h5 > $W/ring_h5.log 2>&1
echo done > $W/chain3.done
