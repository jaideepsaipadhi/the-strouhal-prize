while [ ! -f /tmp/chain6.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5
mkdir -p /tmp/cplH_a22; cp /tmp/cplR3/orb.npz /tmp/cplH_a22/; KW=3 ND=22 NE=44 ./cplrun.sh /tmp/cplH_a22/orb.npz /tmp/cplH_a22 /tmp/cplR3/w.npz > /tmp/cplH_a22/log 2>&1
cd ../a901; . /tmp/env900.sh; python3 outdirs.py b > /tmp/outdirs_b.log 2>&1
ORBF=orbit_s5.npz python3 gres.py join=/tmp/cplR4/g.npz,/tmp/cplR4/gin.npz g1620=/tmp/cplH_a20/g.npz,/tmp/cplH_a16/g.npz g2022=/tmp/cplH_a22/g.npz,/tmp/cplH_a20/g.npz > /tmp/gres5.log 2>&1
echo done > /tmp/chain7.done
