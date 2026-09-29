#!/bin/bash
# THE ARGUMENT-PRINCIPLE ROUTE TO ITEM 4. No eigensolver, no converged sigma.
#   cd /root/cyl/prod && nohup ./RUN_WIND.sh > wind.log 2>&1 &   then   tail -f wind.log
#
# N(Gamma) = winding number of det(J - lam B) is an INTEGER, so it tolerates enormous relative error.
# det(J - lam B) is a POLYNOMIAL, so N must be a NON-NEGATIVE INTEGER -- a negative or non-integer
# result is PROOF OF UNDER-RESOLUTION, not a result. max|d arg| < pi/2 certifies the unwrap.
set -u; cd "$(dirname "$0")"
export SSRC_M0=${SSRC_M0:-40}
echo "=== 1. validation: N = 1 around the known eigenvalue, 0 in empty regions ==="
python3 wtest2.py
echo
echo "=== 2. the crossing: N vs Re, then N vs R_n at fixed Re ==="
python3 wcross.py
