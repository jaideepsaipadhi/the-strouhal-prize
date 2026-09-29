#!/bin/bash
# 153 queue: two parallel lanes (2 cores). outputs e3_rows.jsonl
cd "$(dirname "$0")"
lane() { for a in "$@"; do set -- $a; OMP_NUM_THREADS=1 python3 e3_run.py $1 $2 $3 $4 2 >> e3_rows.jsonl 2>> e3_rows.err; done; }
lane "200 1 0 1" "300 1 0 1" "500 1 0 1" "200 16 0 1" "500 16 0 1" "300 1 1 1" "100 16 1 1" "300 16 1 1" "100 1 0 1" &
lane "200 2 0 1" "300 2 0 1" "500 2 0 1" "200 4 0 1" "300 4 0 1" "500 4 0 1" "200 8 0 1" "300 8 0 1" "500 8 0 1" "300 4 1 1" "300 2 1 1" "300 8 1 1" "100 8 0 1" "100 2 0 1" &
wait
