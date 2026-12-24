cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=6
run(){ mkdir -p /tmp/cplW_$1; cp /tmp/cpl8/orb.npz /tmp/cplW_$1/; KW=$2 ND=$3 NE=$4 ./cplrun.sh /tmp/cplW_$1/orb.npz /tmp/cplW_$1 /tmp/cpl8/w.npz > /tmp/cplW_$1/log 2>&1; }
run c6 6 16 32; run ref4 4 20 40; run f4 4 24 48; echo done > /tmp/chainW.done
