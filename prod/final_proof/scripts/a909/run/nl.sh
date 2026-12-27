# quadratic term on the explicit part, strong test norm.   nl.sh ND LOG      env CR
. /tmp/w909/envS.sh; export KB=8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz CORR=$CR
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
KT=${KTT:-6} RM=${RMM:-1000} HS=1.4 HMAX=4 NXI=${NXX:-30} STRONG=${STRONG:-1} python3 nl35.py $1 > /tmp/w909/$2.log 2>&1
