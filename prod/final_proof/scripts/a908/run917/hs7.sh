# hs5.sh LOG K nxi hs RM   env PMODE W912
. /tmp/w909/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RESL=1 KB=2 NIT=30; cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; bash /tmp/w915/guard.sh ${LIMG:-1.0} python3 /tmp/w917/hs7.py $2 $3 $4 $5 - 1 > /tmp/w915/$1.log 2>&1
