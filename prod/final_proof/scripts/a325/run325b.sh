#!/bin/sh
# 325 batch part 2 (lean: _tgt only where the fold could lie above A1 = 0.2228).
export OMP_NUM_THREADS=1 NXI=80
r() { tag=$1; shift; env "$@" OUT=f325_$tag.json python3 street325.py > f325_$tag.log 2>&1; }
LT=0.447839
( r K4_n64_e1_fold KC=4 NC=64 NETA=1 NK=0; r K4_n64_e1_tgt KC=4 NC=64 NETA=1 NK=0 LMAX=$LT; r K4_n64_e2_fold KC=4 NC=64 NETA=2 NK=0; r K4_n64_e2_tgt KC=4 NC=64 NETA=2 NK=0 LMAX=$LT; r K4_n64_e3_fold KC=4 NC=64 NETA=3 NK=0; r K4_n64_e6_fold KC=4 NC=64 NETA=6 NK=0 ) &
( r K4_n48_e5_fold KC=4 NC=48 NETA=5 NK=0; r K4_n48_e6_fold KC=4 NC=48 NETA=6 NK=0; r K4_n48_e8_fold KC=4 NC=48 NETA=8 NK=0; r K4_n64_e4_fold KC=4 NC=64 NETA=4 NK=0 ) &
wait
