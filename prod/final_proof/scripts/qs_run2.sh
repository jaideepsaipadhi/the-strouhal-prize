#!/bin/sh
# 128: production-resolution (doc80 scale 1.0) runs of qs_core.py; each < 10 min; run after qs_run.sh
cd "$(dirname "$0")"
while pgrep -f qs_run.sh >/dev/null; do sleep 10; done
r() { tag=$1; shift; echo "== $tag: $*" ; OMP_NUM_THREADS=2 timeout 590 python3 qs_core.py "$@" 2>&1 | grep -v -i warn > qs_$tag.log; }
r s1_k90  1.0 4 2 90
r s1_k289 1.0 4 2 289
r s1_k25  1.0 4 2 25
r s1_Lt8  1.0 8 2 200
r s1_Mc3  1.0 4 3 200
export QS_PERE=1; r s1_pe 1.0 4 2 200; unset QS_PERE
export QS_PFAR=1.35; r s1_pfar1.35 1.0 4 2 200; unset QS_PFAR
