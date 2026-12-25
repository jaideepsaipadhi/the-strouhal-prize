#!/bin/bash
# 908: polish the coupled orbit: outer solve -> closure data -> Newton (g6, K=16) -> outer solve.  resumable: each stage writes a file
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908; W=/tmp/w908; . /tmp/env903.sh; O="env RMAX=1e7 PD=7 NQ=6 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2"
[ -f $W/trace_h1.npz ] || python3 traces.py $W/trace_h1.npz > $W/tr_h1.log 2>&1
grep -q ALLDONE $W/base_h1.log 2>/dev/null || $O python3 base2.py 8 48 1.0 h1 $W/trace_h1.npz e > $W/base_h1.log 2>&1
[ -f $W/gin_h1.npz ] || $O python3 newg.py h1 $W/trace_h1.npz $W/gin_e.npz $W/gin_h1.npz > $W/newg_h1.log 2>&1
[ -f $W/newton_h.done ] || ( cd ../a894; GAL_BC_G=$W/gin_h1.npz PCLEAN=1 python3 newton.py 16 1 1e-4 > $W/newton_h.log 2>&1 && grep -q ALLDONE $W/newton_h.log && cp /tmp/b903/orbit_K16.npz $W/orbit_h2.npz && touch $W/newton_h.done )
[ -f $W/trace_h2.npz ] || python3 traces.py $W/trace_h2.npz > $W/tr_h2.log 2>&1
grep -q ALLDONE $W/base_h2.log 2>/dev/null || $O python3 base2.py 8 48 1.0 h2 $W/trace_h2.npz h1 > $W/base_h2.log 2>&1
[ -f $W/gin_h2.npz ] || $O python3 newg.py h2 $W/trace_h2.npz $W/gin_h1.npz $W/gin_h2.npz > $W/newg_h2.log 2>&1
echo done > $W/chain908.done
