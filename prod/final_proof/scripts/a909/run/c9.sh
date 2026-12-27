# constants of the abstract part.  c9.sh LOG KINDS K nxi hs RM      env WX
. /tmp/w909/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RESL=1 KB=${KBC:-2} KINDS=$2 NIT=${NIT:-30}
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; python3 const9.py $3 $4 $5 $6 - 1 > /tmp/w909/$1.log 2>&1
