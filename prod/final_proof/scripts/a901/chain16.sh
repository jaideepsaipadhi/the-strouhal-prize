cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G
export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' NT=1024 OUTER=5 KW=6 T=2
mkdir -p /tmp/cplR5; cp /tmp/cplR4/orb.npz /tmp/cplR5/
[ -f /tmp/cplR5/g.npz ] || ./cplrun.sh /tmp/cplR5/orb.npz /tmp/cplR5 /tmp/cplR4/w.npz > /tmp/cplR5/log 2>&1
cd ../a901; . /tmp/env900.sh
[ -f /tmp/jump5_y.npz ] || ORBF=orbit_s5.npz python3 gres.py jump5=/tmp/cplR5/g.npz,/tmp/cplR4/gin.npz wgrid=/tmp/cplP_b22/g.npz,/tmp/cplP_b20/g.npz > /tmp/gres16.log 2>&1
cd ../a894; mkdir -p /tmp/cplR6; cp /tmp/jump5_gin.npz /tmp/cplR6/gin.npz
[ -f /tmp/b900/orbit_s6.npz ] || { cp /tmp/b900/orbit_s5.npz /tmp/b900/orbit_K16.npz; GAL_BC_G=/tmp/jump5_gin.npz python3 newton.py 16 1 1e-3 > /tmp/cplR6/newton.log 2>&1 && grep -q ALLDONE /tmp/cplR6/newton.log && cp /tmp/b900/orbit_K16.npz /tmp/b900/orbit_s6.npz; }
python3 packorb.py 10 /tmp/cplR6/orb.npz /tmp/b900/orbit_s6.npz > /tmp/cplR6/pack.log 2>&1; unset GAL_BC_G
[ -f /tmp/b900/orbit_s6.npz ] && [ ! -f /tmp/cplR6/g.npz ] && ./cplrun.sh /tmp/cplR6/orb.npz /tmp/cplR6 /tmp/cplR5/w.npz > /tmp/cplR6/log 2>&1; echo done > /tmp/chain16.done
