#!/bin/bash
# 281 local model-profile runs (orbit end, R0 200, theta 1/4 twist, c_J 0.15, sigma 1e-3)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 THETA=0.25 CJ=0.15 SIGMA=1e-3 N=161 SMAX=1500 DS=10
stream=$1
if [ "$stream" = a ]; then
 for A in 0.05 0.085 0.3 0.86; do for CS in 1 51.7; do
  KC=1 MODE=lognorm A1=$A CN_SCALE=$CS OUT=loc_K1_ln_A${A}_cs${CS}.json python3 uprime.py
  KC=1 MODE=propagate T_STRIDE=10 A1=$A CN_SCALE=$CS OUT=loc_K1_pr_A${A}_cs${CS}.json python3 uprime.py
 done; done
 for A in 0.3 0.86; do KC=1 MODE=lognorm A1=$A OUT=loc_ORIG_K1_A${A}.json python3 orig_enclose_u_prime.py; done
else
 for A in 0.05 0.085 0.3 0.86; do for CS in 1 51.7; do
  KC=3 MODE=lognorm A1=$A CN_SCALE=$CS OUT=loc_K3_ln_A${A}_cs${CS}.json python3 uprime.py
 done; done
fi
