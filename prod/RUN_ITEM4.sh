#!/bin/bash
# ITEM 4, FIXED LADDER. a, Nt, dxi fixed ONCE from the wake criterion at the LARGEST R_n; only R_n varies.
#   cd /root/cyl/prod && nohup ./RUN_ITEM4.sh > item4.log 2>&1 &   ;  tail -f item4.log
# SSRC_M0 caps the s_src quadrature mode range -- WITHOUT IT ONE STEADY SOLVE AT Nt=160 TAKES > 8 MIN.
set -u; cd "$(dirname "$0")"
export SSRC_M0=${SSRC_M0:-40}
echo "=== gate: MMS must be order 2 ==="; python3 mmsom.py || exit 1
echo; echo "=== M0 truncation check (must be <1e-6) ==="; python3 m0chk.py
echo; echo "=== the fixed ladder + fit ==="; python3 fixladder.py
