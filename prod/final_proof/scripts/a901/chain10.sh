while [ ! -f /tmp/chain9.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a901; . /tmp/env900.sh; python3 modeorb.py; cd ../a894; unset GAL_BC_G
export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5 KW=4 ND=16 NE=32
for n in base mU mV d0; do [ -f /tmp/cplG_$n/g.npz ] && continue; mkdir -p /tmp/cplG_$n; cp /tmp/dir_${n}_orb.npz /tmp/cplG_$n/orb.npz; ./cplrun.sh /tmp/cplG_$n/orb.npz /tmp/cplG_$n /tmp/cplR4/w.npz > /tmp/cplG_$n/log 2>&1; done
cd ../a901; . /tmp/env900.sh; python3 outdirs.py b /tmp/cplG_ mU,mV,d0 > /tmp/outdirs_G.log 2>&1; echo done > /tmp/chain10.done
