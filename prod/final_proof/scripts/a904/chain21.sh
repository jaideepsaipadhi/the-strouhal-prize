while [ ! -f /tmp/chain20.done ]; do sleep 5; done
[ -f /tmp/b903/k16.done ] || exit 1
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env903.sh; mkdir -p /tmp/cplR7; cp /tmp/jump5_gin.npz /tmp/cplR7/gin.npz
cp /tmp/b903/orbit_K16.npz /mnt/user-data/outputs/b896/orbit_g6_K16.npz
python3 packorb.py 10 /tmp/cplR7/orb.npz /tmp/b903/orbit_K16.npz > /tmp/cplR7/pack.log 2>&1; unset GAL_BC_G
export CSPEC='12,11,272,10,G8:2:44:1,Z8.0:96' NT=1024 OUTER=5 KW=6 T=2
[ -f /tmp/cplR7/g.npz ] || ./cplrun.sh /tmp/cplR7/orb.npz /tmp/cplR7 /tmp/cplR6/w.npz > /tmp/cplR7/log 2>&1
cd ../a901; . /tmp/env900.sh; ORBF=orbit_s6.npz python3 gres.py jump7=/tmp/cplR7/g.npz,/tmp/cplR7/gin.npz > /tmp/gres21.log 2>&1; echo done > /tmp/chain21.done
