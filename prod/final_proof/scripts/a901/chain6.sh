while [ ! -f /tmp/chain5.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a901; . /tmp/env900.sh
[ -f /tmp/dir_e1.npz ] || python3 outdirs.py a > /tmp/outdirs_a.log 2>&1
cp /tmp/cplR4/orb.npz /tmp/dir_base_orb.npz; cd ../a894; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5 KW=4 ND=16 NE=32
for n in base d1 d0 e1; do [ -f /tmp/cplD_$n/g.npz ] && continue; mkdir -p /tmp/cplD_$n; cp /tmp/dir_${n}_orb.npz /tmp/cplD_$n/orb.npz; ./cplrun.sh /tmp/cplD_$n/orb.npz /tmp/cplD_$n /tmp/cplR3/w.npz > /tmp/cplD_$n/log 2>&1; done; echo done > /tmp/chain6.done
