#!/bin/sh
# 325 batch (2 cores). Fold and ||J^-1|| at A1 = 0.2228 (lam = 0.2228/0.4975) vs n_eta, n; true per-mode BS.
export OMP_NUM_THREADS=1 NXI=80
r() { tag=$1; shift; env "$@" OUT=f325_$tag.json python3 street325.py > f325_$tag.log 2>&1; }
LT=0.447839
job() { n=$1; e=$2; r K4_n${n}_e${e}_fold KC=4 NC=$n NETA=$e NK=0; r K4_n${n}_e${e}_tgt KC=4 NC=$n NETA=$e NK=0 LMAX=$LT; }
python3 bsdiag325.py > bsdiag325.log 2>&1
( for e in 1 3 5 7; do job 48 $e; done; for e in 2 4 6 8; do job 64 $e; done ) &
( for e in 2 4 6 8; do job 48 $e; done; for e in 1 3 5 7; do job 64 $e; done ) &
wait
r K4_n64_e3_blind KC=4 NC=64 NETA=3 NK=0 MODEBLIND=1
