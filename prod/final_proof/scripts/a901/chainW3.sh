while [ ! -f /tmp/cplR2/done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5
run(){ [ -f /tmp/cplN_$1/g.npz ] && return; mkdir -p /tmp/cplN_$1; cp /tmp/cplR2/orb.npz /tmp/cplN_$1/; KW=$2 ND=$3 NE=$4 ./cplrun.sh /tmp/cplN_$1/orb.npz /tmp/cplN_$1 /tmp/cplR2/w.npz > /tmp/cplN_$1/log 2>&1; }
run c6 6 16 32; run c8 8 16 32; run g20 4 20 40; run g22 4 22 44; echo done > /tmp/chainW3.done
