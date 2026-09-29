#!/bin/bash
# N-STABILITY OF ||M^{-1}||_X.  Factor >2 in n between the first and last row (the sec-17 lesson):
#   42x34 -> n=2857 ;  60x48 -> n=5761 ;  84x68 -> n=11425.
# The X-norm is the one the analysis uses; the l^inf number from certom is NOT it.
set -u; cd "$(dirname "$0")"; export SSRC_M0=40
for g in "42 34" "60 48" "84 68"; do
  set -- $g
  echo "=== Nr=$1 Nt=$2 ==="
  CNR=$1 CNT=$2 CRN=32 CRE=58 python3 -u certx.py || echo "   FAILED (likely memory) at Nr=$1 Nt=$2"
  echo
done
