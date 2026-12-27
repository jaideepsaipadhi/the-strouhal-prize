# full verification of (A): stageE.sh ETA TAG ; env NTH ; all time harmonics, all fields supported in r < 1e6
. /tmp/w909/env.sh
export ETA=$1; T=$2; HF=${HF:-1}; NTH=${NTH:-2}; export OMP_NUM_THREADS=$NTH OPENBLAS_NUM_THREADS=$NTH
export FUN=${FUN:-/tmp/w909/modes_f5.npz} FCUT=3000,10000 LMAX=${LMAX:-.01} BMARG=${BMARG:-.05} BREL=${BREL:-.5} RESL=1 KB=8
p=/tmp/w909/$T
RB=48 SAVE=${p}_48.npz python3 cell2.py 3 $HF > ${p}_1.log 2>&1
RA=48 RB=120 LOAD=${p}_48.npz SAVE=${p}_120.npz python3 cell2.py 3 $HF > ${p}_2.log 2>&1
RA=120 RB=400 LOAD=${p}_120.npz SAVE=${p}_400.npz python3 cell2.py 3 $HF > ${p}_3.log 2>&1
HR='.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,5,6,7,9,14,1e7' KB=3 RA=400 RB=1050 LOAD=${p}_400.npz SAVE=${p}_1050.npz python3 cell2.py 3 $HF > ${p}_4.log 2>&1
FIN=${p}_final.npz KB=1 RA=1050 RB=1e6 LOAD=${p}_1050.npz OUTER=D python3 cell2.py 3 $HF > ${p}_5.log 2>&1
