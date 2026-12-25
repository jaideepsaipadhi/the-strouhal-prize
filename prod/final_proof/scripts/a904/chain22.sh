while [ ! -f /tmp/chain21.done ]; do sleep 5; done
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a894; . /tmp/env903.sh
NEWG='12,272,16' GR='G8:2:44:1' GSRC=/tmp/jump5_gin.npz python3 fine0.py 12 304 96 10 > /tmp/fine_g6.log 2>&1
NEWG='12,272,16' GR='G8:2:44:1' python3 where.py 304 12 96 10 >> /tmp/fine_g6.log 2>&1; echo done > /tmp/chain22.done
