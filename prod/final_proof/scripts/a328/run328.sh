#!/bin/sh
# 328 batch: exact unrescaled triples (TNORM=global), exact OU, arclength fold.  K_c 4 (n 48, 64), K_c 2 (n 96).
export OMP_NUM_THREADS=1 NXI=80
r() { tag=$1; shift; [ -f f328_$tag.json ] || env "$@" OUT=f328_$tag.json python3 street328.py > f328_$tag.log 2>&1; }
( for e in 1 2 3 4 5 6 7 8; do r K4_n48_e${e}_glob KC=4 NC=48 NETA=$e; done
  for e in 1 2 3 4 5 6 7 8; do r K4_n48_e${e}_class KC=4 NC=48 NETA=$e TNORM=class; done
  for e in 1 2 3 4 6 8; do r K2_n96_e${e}_glob KC=2 NC=96 NETA=$e; done ) &
( for e in 1 2 3 4 5 6 7 8; do r K4_n64_e${e}_glob KC=4 NC=64 NETA=$e; done
  for e in 2 4 6 8; do r K4_n48_e${e}_drop KC=4 NC=48 NETA=$e CLOSE=drop; done
  for e in 1 2 3 4 6 8; do r K2_n64_e${e}_glob KC=2 NC=64 NETA=$e; done ) &
wait
