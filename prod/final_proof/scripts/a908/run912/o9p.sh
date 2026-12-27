# orb9 pass.  o9.sh DOUT WAKEOUT|- KSET nxi hs NIT     env PD NQ OTH START|PROJ|FROM KENDS mesh
. /tmp/w909/orb.sh; export PYTHONWARNINGS=ignore PD=${PD9:-9} NQ=${NQ9:-8} KB=${KBM:-4} NT=${NTT:-20} OMP_NUM_THREADS=${NTH:-2} OPENBLAS_NUM_THREADS=${NTH:-2}
export WAKE=${WK:-/tmp/w912/wkA.npz} WAKE0=$WK0 CORR2=${C2:-/tmp/w909/oG.npz,/tmp/w909/oH.npz,/tmp/w912/pA.npz}
W=$2; [ "$W" = "-" ] && python3 ${PROG:-orb9.py} $3 $4 $5 $6 $1 || python3 ${PROG:-orb9.py} $3 $4 $5 $6 $1 $2 ${RCF:-200000}
