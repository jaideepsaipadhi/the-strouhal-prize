cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env900.sh; unset GAL_BC_G; export CSPEC='10,10,272,10,G8:2:44:1,Z8.0:96'
OUTER=7 ./cplrun.sh /tmp/cpl7/orb.npz /tmp/cpl7 /tmp/cpl6/w.npz > /tmp/cpl7/log 2>&1
OUTER=7 ./cplrun.sh /tmp/cplU/orb.npz /tmp/cplU /tmp/cpl6/w.npz > /tmp/cplU/log 2>&1
echo done > /tmp/chain1.done
