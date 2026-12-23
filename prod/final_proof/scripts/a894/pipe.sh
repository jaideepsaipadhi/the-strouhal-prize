#!/bin/bash
# usage: pipe.sh K nsteps : probe -> factor -> Newton, resumable. Needs SPEC, B894, GAL_BC_G (and RED_WOUT) in the environment.
cd "$(dirname "$0")"; K=$1; L=$B894
python3 probe2.py 0 0 1 > $L/q0.log 2>&1 & python3 probe2.py 1 0 1 > $L/q1.log 2>&1; wait
python3 build.py 0 2 $K > $L/bf0.log 2>&1 & python3 build.py 1 2 $K > $L/bf1.log 2>&1; wait
python3 newton.py $K $2 1e-3 > $L/newton.log 2>&1
