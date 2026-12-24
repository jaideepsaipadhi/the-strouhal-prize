while [ ! -f /tmp/chain10.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a901; . /tmp/env900.sh
ORBF=orbit_s5.npz python3 gres.py b2022=/tmp/cplB_b22/g.npz,/tmp/cplB_b20/g.npz b1620=/tmp/cplB_b20/g.npz,/tmp/cplB_b16/g.npz fix=/tmp/cplB_b20/g.npz,/tmp/cplH_a20/g.npz > /tmp/gres11.log 2>&1
echo done > /tmp/chain11.done
