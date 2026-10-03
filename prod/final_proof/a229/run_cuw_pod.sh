#!/usr/bin/env bash
# 229 pod launcher: full-grid certified sup of C_u^W (+ wall) with cuw_pod.py (v62 fixes).
# Usage: bash run_cuw_pod.sh [T=63] [NPROC=nproc-6]      -> log pod_T<T>.log, result cuw_pod_T<T>.json (.partial on FAIL)
set -euo pipefail
cd "$(dirname "$0")"
T="${1:-63}"
NP="${2:-$(( $(nproc) > 8 ? $(nproc) - 6 : $(nproc) ))}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CUW_CACHE_MAX="${CUW_CACHE_MAX:-400000}" CUW_MAXTASK="${CUW_MAXTASK:-50}"
python -c "import flint" || { echo "python-flint missing: pip install python-flint==0.9.*"; exit 1; }
LOG="pod_T${T}.log"
echo "launch $(date -Is) T=$T NP=$NP host=$(hostname)" > "$LOG"
nohup python -u cuw_pod.py "$T" "$NP" >> "$LOG" 2>&1 &
echo "pid $! -> $LOG  (tail -f a229/$LOG; result a229/cuw_pod_T${T}.json)"
