#!/bin/sh
# px_run.sh: runs the fft part in two parallel chains (each python run ~6-9 min on 2 cores)
cd "$(dirname "$0")"
( for r in 10 30; do python3 px_scan.py fft $r > px_fft_$r.log 2>&1; done ) &
( for r in 20 50; do python3 px_scan.py fft $r > px_fft_$r.log 2>&1; done ) &
wait
