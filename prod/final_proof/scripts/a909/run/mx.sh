# pointwise size of the explicit part on the grid of const9.py:  mx.sh K nxi hs RM OUT      env CR
. /tmp/w909/envS.sh; export KB=8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 A908=/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908
export MODES=f5 FCUT=3000,10000 NOBASE=1 CERT=/tmp/w909/cl_h.npz CORR=$CR
cd /home/claude/the-strouhal-prize/prod/final_proof/scripts/a909; python3 mx9.py $1 $2 $3 $4 $5 > /tmp/w909/mx.log 2>&1
