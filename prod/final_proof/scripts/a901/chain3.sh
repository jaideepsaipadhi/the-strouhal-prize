while [ ! -f /tmp/chain2.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96'
OUTER=7 ./cplrun.sh /tmp/cplL/orb.npz /tmp/cplL /tmp/cpl7/w.npz > /tmp/cplL/log 2>&1
echo done > /tmp/chain3.done
