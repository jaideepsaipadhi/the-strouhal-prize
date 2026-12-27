# as farB.sh but the Schur complement on the line r = R is kept.   farK.sh R CHI0,CHI1 TAG [RA LOAD]
. /tmp/w909/env.sh
export ETA=.3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FUN=/tmp/w909/modes_f5.npz FCUT=3000,10000 LMAX=.01 BMARG=.05 BREL=.5 RESL=1 KB=1 RWK=1000 TXL=$1 CHI=$2
HR='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,60,150,'$(python3 -c "print(.04*$1)") SAVE=/tmp/w909/K_$3.npz RA=${4:-1050} RB=$1 LOAD=${5:-/tmp/w909/E_1050.npz} python3 cell2.py 3 1 > /tmp/w909/K_$3.log 2>&1
