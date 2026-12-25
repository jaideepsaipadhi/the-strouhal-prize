cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G
export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5 KW=4 ND=16 NE=32 XN=46.5
for n in base mU d1 e1 d0 mV; do [ -f /tmp/cplX_$n/g.npz ] && continue; mkdir -p /tmp/cplX_$n; cp /tmp/dir_${n}_orb.npz /tmp/cplX_$n/orb.npz; ./cplrun.sh /tmp/cplX_$n/orb.npz /tmp/cplX_$n /tmp/cplR4/w.npz > /tmp/cplX_$n/log 2>&1; done
cd ../a901; . /tmp/env900.sh; python3 outdirs.py b /tmp/cplX_ mU,d1,e1,d0,mV > /tmp/outdirs_X.log 2>&1; echo done > /tmp/chain30.done
