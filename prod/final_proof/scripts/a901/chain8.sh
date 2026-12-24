cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=6 KW=3
run(){ [ -f /tmp/cplB_$1/g.npz ] && return; mkdir -p /tmp/cplB_$1; cp /tmp/cplR4/orb.npz /tmp/cplB_$1/; ND=$2 NE=$3 ./cplrun.sh /tmp/cplB_$1/orb.npz /tmp/cplB_$1 /tmp/cplR4/w.npz > /tmp/cplB_$1/log 2>&1; }
run b20 20 40; run b22 22 44; run b16 16 32; echo done > /tmp/chain8.done
