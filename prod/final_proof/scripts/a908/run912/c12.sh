# constants of the steady part.   c12.sh LOG K nxi hs RM     env W912 BOX NIT KBC
. /tmp/w909/env.sh; export OMP_NUM_THREADS=${NTH:-1} OPENBLAS_NUM_THREADS=${NTH:-1} RESL=1 KB=${KBC:-1} NIT=${NIT:-30}
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; python3 const912.py $2 $3 $4 $5 - 1 > /tmp/w912/$1.log 2>&1
