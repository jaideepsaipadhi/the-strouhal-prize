#!/bin/bash
# usage: cplloop.sh first last : round n: orbit_r(n-1) -> W -> g_out(n) -> Anderson -> g_in(n) -> orbit_r(n).  Files in /tmp/cplN.  Resumable by round.
D=$(cd "$(dirname "$0")"; pwd); cd $D
for n in $(seq $1 $2); do p=$((n-1)); C=/tmp/cpl$n; mkdir -p $C; . /tmp/env899.sh
 [ -f /tmp/b899/orbit_r$n.npz ] && continue
 cp /tmp/b899/orbit_r$p.npz /tmp/b899/orbit_K16.npz; python3 packorb.py 10 $C/orb.npz > $C/pack.log
 [ -f $C/g.npz ] || env -u GAL_BC_G ./cplrun.sh $C/orb.npz $C /tmp/cpl$p/w.npz > $C/log 2>&1
 a=""; for i in $(seq 1 $n); do q=$((i-1)); a="$a /tmp/cpl$q/gin.npz /tmp/cpl$i/g.npz"; done
 python3 mixg.py $C/gin.npz $a > $C/mix.log 2>&1 || exit 1
 GAL_BC_G=$C/gin.npz python3 newton.py 16 1 1e-3 > $C/newton.log 2>&1; cp /tmp/b899/orbit_K16.npz /tmp/b899/orbit_r$n.npz; cp $C/gin.npz /mnt/user-data/outputs/b896/cpl${n}_gin.npz; cp $C/w.npz /mnt/user-data/outputs/b896/cpl${n}_w.npz; cp /tmp/b899/orbit_r$n.npz /mnt/user-data/outputs/b896/
done; echo ALLDONE > /tmp/cplloop.done
