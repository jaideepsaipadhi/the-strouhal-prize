cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh
python3 build.py 0 1 16 > /tmp/b900/bf2.log 2>&1
GAL_BC_G=/tmp/cpl8/gin.npz python3 newton.py 16 1 3e-3 > /tmp/cpl8/newton.log 2>&1; cp /tmp/b900/orbit_K16.npz /tmp/b900/orbit_s2.npz; cp /tmp/b900/orbit_s2.npz /tmp/cpl8/gin.npz /mnt/user-data/outputs/b896/
unset GAL_BC_G; python3 packorb.py 10 /tmp/cpl8/orb.npz /tmp/b900/orbit_s2.npz > /tmp/cpl8/pack.log; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96'
OUTER=6 ./cplrun.sh /tmp/cpl8/orb.npz /tmp/cpl8 /tmp/cplL/w.npz > /tmp/cpl8/log 2>&1; echo done > /tmp/chain4.done
