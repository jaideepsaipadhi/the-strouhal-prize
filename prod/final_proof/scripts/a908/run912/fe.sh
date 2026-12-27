. /tmp/w909/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RESL=1 KB=${KBC:-2} CERT=/tmp/w909/cl_h.npz MODES=f5 FCUT=3000,10000
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; nice -n 19 python3 func912.py $1 $2 $3 $4 - 1
