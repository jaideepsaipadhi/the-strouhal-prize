#!/usr/bin/env bash
# pod_bench.sh -- certinv2 v2 pod calibration (74_CERTINV2_V2.md Sec.3).  Run ALONE on the pod (<= 60 GB).
#
# BUNDLE (sandbox side; prints one base64 line to paste):
#   cd final_proof/scripts && tar czf - certinv2.py certinv.py pod_bench_helper.py pod_bench.sh | base64 -w0; echo
#   (or:  bash pod_bench.sh bundle)
# UNPACK (pod side):
#   mkdir -p /workspace/fp && cd /workspace/fp && base64 -d <<'B64' | tar xzf -
#   <paste the line>
#   B64
# RUN (pod):
#   cd /workspace/fp && nohup bash pod_bench.sh > /dev/null 2>&1 &   # log: bench_MMDD_HHMM.log; the SUMMARY block
#   is printed at its end; re-print any time with:  bash pod_bench.sh summary bench_MMDD_HHMM.log
# Knobs (env): SIZES="2e4 5e4 1e5" BIG=1 (adds 2e5 3.75e5) CFGS="1xB 16x8 64x2" (WxT; B = best single-process
#   thread count found in stage 2) THREADS="1 16 64 128" LIMIT=60 (GB, tree RSS kill) TMAX=5400 (s per cal job)
#   SKIP="reg,blas,mp,cal" (comma list of stages to skip)
set -u
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
PY=${PY:-python3}
SIZES=${SIZES:-"2e4 5e4 1e5"}; [ "${BIG:-0}" = 1 ] && SIZES="$SIZES 2e5 3.75e5"
THREADS=${THREADS:-"1 16 64 128"}; CFGS=${CFGS:-"1xB 16x8 64x2"}; LIMIT=${LIMIT:-60}; TMAX=${TMAX:-5400}
SKIP=${SKIP:-""}
thr() { export OPENBLAS_NUM_THREADS=$1 OMP_NUM_THREADS=$1 MKL_NUM_THREADS=$1 BLIS_NUM_THREADS=$1; }
skip() { case ",$SKIP," in *",$1,"*) return 0;; esac; return 1; }

summary() {
  $PY - "$1" <<'EOF'
import sys, json
R = [json.loads(l[7:]) for l in open(sys.argv[1]) if l.startswith('RESULT ')]
f = lambda x, p='%.3g': ('-' if x is None else p % x)
for r in R:
    if r['mode'] == 'info': print('INFO', json.dumps(r))
print('\n== BLAS (one process, T threads) ==\n  T | GEMM n^3 GF/s | GEMM ne x ne x g GF/s | LU GF/s')
for r in R:
    if r['mode'] == 'blas': print('%4d | %8.1f (n=%d) | %8.1f (%s) | %8.1f' % (r['T'], r['gemm_GF'], r['n'], r['gemm_shape_GF'], r['gemm_shape'], r['lu_GF']))
print('\n== BLAS (P concurrent processes x T threads, DGEMM 3000^3) ==\n   P x T | aggregate GF/s | per-proc min..max')
for r in R:
    if r['mode'] == 'blasmp': print('%4d x %-3d | %9.1f | %.1f .. %.1f' % (r['P'], r['T'], r['aggregate_GF'], r['per_proc_GF_min'], r['per_proc_GF_max']))
print('\n== certinv2 calibration (synthetic SE-like chain, pe 0.9; ratio = bound / exact float row sum of the argmax row) ==')
print('       n  diag   E     b    ne |  WxT   | t/s (p1/if/p2)          | treeGB parGB wGB* | bound        ratio-1   cF       refined   | model GF/s')
for r in R:
    if r['mode'] != 'cal': continue
    if 'error' in r: print('  %s ERROR %s' % (r.get('n', '?'), r['error'])); continue
    print('%8d %5.2f %3d %5d %5d | %3dx%-3d | %7.1f (%.0f/%.0f/%.0f) | %5.1f %5.1f %5.2f | %.6e %8s %.1e %9s | %s' % (
        r['n'], r['diag'], r['E'], r['b'], r['ne'], r['W'], r['T'], r['t'], r['t_pass1'], r['t_iface'], r['t_pass2'],
        r['peak_tree_GB'], r['peak_parent_GB'], r['worker_GB_model'], r['bound'],
        f(None if r['ratio'] is None else r['ratio'] - 1, '%.1e'), r['cF'], r['refined'], f(r['model_GFs'], '%.1f')))
print('  (treeGB = peak sum of PSS over the process tree (VmRSS if smaps_rollup is missing); parGB = parent ru_maxrss; wGB* = per-worker model)')
EOF
}

case "${1:-run}" in
  bundle) tar czf - certinv2.py certinv.py pod_bench_helper.py pod_bench.sh | base64 -w0; echo; exit 0;;
  summary) summary "${2:-bench.log}"; exit 0;;
esac

LOG=${LOG:-$HERE/bench_$(date +%m%d_%H%M).log}; exec > >(tee -a "$LOG") 2>&1
echo "=== pod_bench start $(date -Is) host $(hostname)  log $LOG"
nproc; free -g | head -2; (lscpu | grep -E 'Model name|Socket|NUMA node\(s\)|Thread|L3') 2>/dev/null
thr 1; $PY pod_bench_helper.py info

if ! skip reg; then
  echo "=== stage 1: regression (1 thread)"; thr 1
  $PY certinv2.py selftest split || echo "REGRESSION FAIL split"
  $PY certinv2.py selftest synth || echo "REGRESSION FAIL synth"
  $PY certinv2.py selftest par   || echo "REGRESSION FAIL par"
  $PY -c "import flint" 2>/dev/null && { $PY certinv2.py selftest arb || echo "REGRESSION FAIL arb"; } || echo "(python-flint missing: arb test skipped)"
fi

BEST=1
if ! skip blas; then
  echo "=== stage 2: single-process BLAS, T threads"
  for t in $THREADS; do thr $t; timeout 900 $PY pod_bench_helper.py blas $t; done | tee blas_stage.tmp
  BEST=$($PY -c "
import json,sys
R=[json.loads(l[7:]) for l in open('blas_stage.tmp') if l.startswith('RESULT ')]
print(max(R,key=lambda r:r['gemm_shape_GF'])['T'] if R else 1)"); rm -f blas_stage.tmp
  echo "best single-process thread count (ne x ne x g GEMM): $BEST"
fi
if ! skip mp; then
  echo "=== stage 2b: P concurrent processes x T threads"
  for pt in 128x1 64x2 16x8 8x16; do P=${pt%x*}; T=${pt#*x}; thr $T; timeout 300 $PY pod_bench_helper.py blasmp $P; done
fi

if ! skip cal; then
  echo "=== stage 3: certinv2 calibration (limit $LIMIT GB tree RSS, $TMAX s per job)"
  run_cal() {  # N W T [diag]
    thr $3; echo "--- cal n~$1 W=$2 T=$3 diag=${4:-4.0} $(date +%T)"
    timeout $TMAX $PY pod_bench_helper.py cal $1 $2 $3 --limit $LIMIT --diag ${4:-4.0} \
      || echo "RESULT {\"mode\": \"cal\", \"n\": \"$1 W$2 T$3\", \"error\": \"exit $? (timeout $TMAX s or killed)\"}"
  }
  for N in $SIZES; do
    for c in $CFGS; do W=${c%x*}; T=${c#*x}; [ "$T" = B ] && T=$BEST; run_cal $N $W $T; done
  done
  run_cal 2e4 16 8 2.02                          # ill-conditioned (k = 0-like) variant
fi
echo "=== pod_bench done $(date -Is)"
echo; echo "################ SUMMARY (paste back) ################"
sleep 1; summary "$LOG"
