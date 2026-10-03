#!/bin/sh
# 328b: where is the global-closure fold (LMAX 4), and the global312 split (keep 312's (1;11) coupling, everything else exact).
export OMP_NUM_THREADS=1 NXI=80
r() { tag=$1; shift; [ -f f328_$tag.json ] || env "$@" OUT=f328_$tag.json python3 street328.py > f328_$tag.log 2>&1; }
( for e in 1 2 3 4 6 8; do r K4_n48_e${e}_g312 KC=4 NC=48 NETA=$e TNORM=global312; done
  for e in 1 2 4 6 8; do r K4_n48_e${e}_globL4 KC=4 NC=48 NETA=$e LMAX=4; done ) &
( for e in 1 2 3 4 6 8; do r K4_n64_e${e}_g312 KC=4 NC=64 NETA=$e TNORM=global312; done
  for e in 1 2 4 6 8; do r K4_n64_e${e}_globL4 KC=4 NC=64 NETA=$e LMAX=4; done ) &
wait
