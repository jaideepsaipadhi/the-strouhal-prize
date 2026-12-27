# r2.sh LOG  : R^2 over all certificates.  env CR KTT HSS HMM HRR RMM NXX STRONG EDG
. /tmp/w909/envS.sh; export KB=8 OMP_NUM_THREADS=${NTH:-2} OPENBLAS_NUM_THREADS=${NTH:-2}
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz CORR=$CR GRAM=/tmp/w909/gram_$1.npz
KT=${KTT:-2} HS=${HSS:-1.} HMAX=${HMM:-1.} HR=${HRR:-900} RM=${RMM:-900} NXI=${NXX:-48} python3 certres4.py $2 $3 > /tmp/w909/$1.log 2>&1
