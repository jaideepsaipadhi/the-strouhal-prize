#!/bin/bash
# 908: coupling cycles with the refined outer grid (finer cells at r=48)
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; W=/tmp/w908; . /tmp/env903.sh; O="env RMAX=1e7 PD=7 NQ=6 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2"; P="env -u SPEC -u B894 -u GAL_BC_G -u RED_WIN -u RED_WOUT -u PCLEAN"
[ -f $W/gin_h6.npz ] || $O python3 newg.py h6 $W/trace_h5.npz $W/gin_h4.npz $W/gin_h6.npz > $W/newg_h6.log 2>&1
[ -f $W/orbit_h7.npz ] || $P python3 polish.py $W/orbit_h5.npz $W/gin_h6.npz $W/orbit_h7.npz > $W/polish_h7.log 2>&1
[ -f $W/trace_h7.npz ] || ORB=$W/orbit_h7.npz python3 traces.py $W/trace_h7.npz > $W/tr_h7.log 2>&1
while [ -f $W/hold ]; do sleep 5; done
grep -q ALLDONE $W/base_h7.log 2>/dev/null || $O python3 base2.py 11 48 1.0 h7 $W/trace_h7.npz h6 2 > $W/base_h7.log 2>&1
$O python3 ring4.py $W/orbit_h7.npz h7 > $W/ring_h7.log 2>&1
echo done > $W/chain4.done
