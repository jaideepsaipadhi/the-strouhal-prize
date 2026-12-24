bash /tmp/R4.sh
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96' KPOST=3 OUTER=5
run(){ [ -f /tmp/cplH_$1/g.npz ] && return; mkdir -p /tmp/cplH_$1; cp /tmp/cplR3/orb.npz /tmp/cplH_$1/; KW=$2 ND=$3 NE=$4 ./cplrun.sh /tmp/cplH_$1/orb.npz /tmp/cplH_$1 /tmp/cplR3/w.npz > /tmp/cplH_$1/log 2>&1; }
run a16 3 16 32; run a20 3 20 40; run a24 3 24 48; echo done > /tmp/chain5.done
