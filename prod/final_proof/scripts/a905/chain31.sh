while [ ! -f /tmp/chain30.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a905
env -u SPEC -u B894 -u RED_WOUT -u RED_WIN -u GAL_BC_G OPENBLAS_NUM_THREADS=1 python3 mode34_a.py > /tmp/m34.log 2>&1
. /tmp/env900.sh; python3 mode34_b.py >> /tmp/m34.log 2>&1
cd ../a894; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5 KW=4 ND=16 NE=32 XN=46.5
for n in m3 m4; do [ -f /tmp/cplX_$n/g.npz ] && continue; mkdir -p /tmp/cplX_$n; cp /tmp/dir_${n}_orb.npz /tmp/cplX_$n/orb.npz; ./cplrun.sh /tmp/cplX_$n/orb.npz /tmp/cplX_$n /tmp/cplR4/w.npz > /tmp/cplX_$n/log 2>&1; done
cd ../a901; . /tmp/env900.sh; python3 outdirs.py b /tmp/cplX_ m3,m4 > /tmp/outdirs_X2.log 2>&1; echo done > /tmp/chain31.done
