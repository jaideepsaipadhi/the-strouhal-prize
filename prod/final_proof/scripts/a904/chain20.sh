while ! grep -q "ALLDONE\|Error" /tmp/gkl.log; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env903.sh; export PCLEAN=1 GAL_BC_G=/tmp/jump5_gin.npz
for k in 7 8 9 10 11 12 13 14 15 16; do [ -f /tmp/b903/F_$(printf %02d $k).mm ] || python3 build.py $k 17 16 > /tmp/b903/bk$k.log 2>&1; done
[ -f /tmp/b903/orbit_g6start.npz ] || python3 - <<'PY'
import numpy as np,os,sys
os.environ['FROM']='/tmp/b900/orbit_s6.npz';os.environ['SPECF']='10,10,272,%d,G8:2:44:1,Z8.0:96'
sys.path.insert(0,'.');exec(open('newgrid.py').read().replace("OUT+'/orbit_init.npz'","OUT+'/orbit_g6start.npz'").replace("open(OUT+'/VTEST','w').write('1')","0"))
PY
[ -f /tmp/b903/orbit_K16.npz ] || cp /tmp/b903/orbit_g6start.npz /tmp/b903/orbit_K16.npz
[ -f /tmp/b903/k16.done ] || { python3 newton.py 16 1 1e-3 > /tmp/b903/newton16.log 2>&1; grep -q ALLDONE /tmp/b903/newton16.log && touch /tmp/b903/k16.done; }
echo done > /tmp/chain20.done
