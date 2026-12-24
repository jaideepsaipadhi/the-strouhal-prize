while [ ! -f /tmp/chain8.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894
( . /tmp/env900.sh; export GAL_BC_G=/tmp/jump4_gin.npz; mkdir -p /tmp/g5K6
[ -f /tmp/b900/orbit_K6.npz ] || python3 -c "
import numpy as np
z=np.load('/tmp/b900/orbit_s5.npz');c=z['c'];h=(len(c)-1)//2;np.savez('/tmp/b900/orbit_K6.npz',c=c[h-6:h+7],Om=z['Om'])"
[ -f /tmp/g5K6/done ] || { python3 newton.py 6 1 1e-3 > /tmp/g5K6/newton.log 2>&1 && touch /tmp/g5K6/done; } )
. /tmp/env903.sh; mkdir -p /tmp/b903
[ -f /tmp/b903/orbit_init.npz ] || FROM=/tmp/b900/orbit_s5.npz SPECF='10,10,272,%d,G8:2:44:1,Z8.0:96' python3 newgrid.py > /tmp/b903/newgrid.log 2>&1
./pipe.sh 6 1; echo done > /tmp/chain9.done
