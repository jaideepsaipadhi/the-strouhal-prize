
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env903.sh
for k in 1 2 3 4 5 6; do python3 build.py $k 7 6 > /tmp/b903/bk$k.log 2>&1; done
python3 newton.py 6 1 1e-3 > /tmp/b903/newton.log 2>&1; echo done > /tmp/chain12.done
