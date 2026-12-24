while [ ! -f /tmp/chain13.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env903.sh; export PCLEAN=1
[ -f /tmp/b903/orbit_K6.npz ] || python3 newton.py 6 1 1e-3 > /tmp/b903/newton.log 2>&1; echo done > /tmp/chain14.done
