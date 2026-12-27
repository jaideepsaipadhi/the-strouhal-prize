# far wake to R with the exact divergence switched on, free data at R plus the tail term of Lemma 5.   farB.sh R CHI0 TAG
. /tmp/w909/env.sh
export ETA=.3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FUN=/tmp/w909/modes_f5.npz FCUT=3000,10000 LMAX=.01 BMARG=.05 BREL=.5 RESL=1 KB=1 RWK=1000 TXL=$1 CHI=$2,$1 CORNER=10
HR='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,60,150,'$(python3 -c "print(.04*$1)") FIN=/tmp/w909/F_final_$3.npz RA=1050 RB=$1 LOAD=/tmp/w909/E_1050.npz OUTER=N python3 cell2.py 3 1 > /tmp/w909/F_$3.log 2>&1
