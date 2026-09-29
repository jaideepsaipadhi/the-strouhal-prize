#!/bin/sh
# 128: sandbox scan chain for qs_core.py (each run < 10 min, sequential). Logs qs_<tag>.log
cd "$(dirname "$0")"
r() { tag=$1; shift; echo "== $tag: $*" ; OMP_NUM_THREADS=2 timeout 590 python3 qs_core.py "$@" 2>&1 | grep -v -i warn > qs_$tag.log; }
r res0.125 0.125 4 2 200
r res0.25  0.25  4 2 200
r res0.5   0.5   4 2 200
r res1.0   1.0   4 2 200
r Mc1  0.25 4 1 200
r Mc4  0.25 4 4 200
r Mc6  0.25 4 6 200
r ksw  0.5 4 2 0,25,90,150,250,289
r Lt8  0.5 8 2 200
QS_PFAR=2.0 r pfar2 0.5 4 2 90,200,289
