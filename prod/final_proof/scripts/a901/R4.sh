cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; mkdir -p /tmp/cplR4

[ -f /tmp/b900/orbit_s5.npz ] || { GAL_BC_G=/tmp/jump4_gin.npz python3 newton.py 16 1 1e-3 > /tmp/cplR4/newton.log 2>&1 && grep -q ALLDONE /tmp/cplR4/newton.log && cp /tmp/b900/orbit_K16.npz /tmp/b900/orbit_s5.npz; }
cp /tmp/jump4_gin.npz /tmp/cplR4/gin.npz; python3 packorb.py 10 /tmp/cplR4/orb.npz /tmp/b900/orbit_s5.npz > /tmp/cplR4/pack.log 2>&1
cp /tmp/b900/orbit_s5.npz /tmp/cplR4/gin.npz /tmp/cplR3/w.npz /mnt/user-data/outputs/b896/ 
unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' NT=1024 OUTER=5 KW=6 T=2
[ -f /tmp/b900/orbit_s5.npz ] && [ ! -f /tmp/cplR4/g.npz ] && ./cplrun.sh /tmp/cplR4/orb.npz /tmp/cplR4 /tmp/cplR3/w.npz > /tmp/cplR4/log 2>&1; echo done > /tmp/cplR4/done
