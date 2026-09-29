#!/usr/bin/env bash
# side_run.sh -- v28 pod side jobs (147_DEFECT_SIDE.md, side/SIDE_RUNBOOK.md).  ONE nohup launch.
# v28 fixes (REFEREE 2026-09-29 147/148/patch S1-S4 + p29 minor):
#   S1  memory: every stage runs under `ulimit -v SIDE_VMEM_GB` (per-process address-space cap, cgroup-independent)
#       AND an external watchdog sums the RSS of THIS side process group (ps -g PGID) and kills it at SIDE_GB (15).
#       BENCH_LIMIT (pod_bench per-job tree RSS kill) defaults to 14 and is refused if > SIDE_GB.
#   S2  kill: the script re-execs itself under `setsid` (verified: PGID == PID), the watchdog runs in its OWN session
#       (so SIGSTOP/TERM of the side group never hits it) and kills with `kill -TERM -- -PGID`, then -KILL after 20 s.
#   S3  CPU: NO pinning.  Thread caps (P29_PAR procs x 1 thread; bench/defect 16 threads), whole tree at nice 10, and
#       the watchdog SIGSTOPs the side group while a run_gal S3 DNS (`gal_dns.py --size doc80`) is alive, SIGCONT after.
#   S4  stamps: stamps/<x>.done only when every command of the stage returned rc=0 (and A: merge ALL FAMILIES OK).
# Stages: A p29 rerun+merge | B pod_bench (16 thr) | C0 defect pol_k16 (bundled) | C defect s2_k16 (waits for S2)
# Env: SIDE_GB (15)  SIDE_VMEM_GB (24)  P29 (/workspace/p29)  P29_PAR (30)  BENCH_LIMIT (14)  GAL_WORK (/workspace/gal_run)
#      S3_PATTERN (regex: python ... gal_dns.py --size doc80)  S3_MODE (stop|ignore)  WD_DT (5 s)  SKIP_STAGES ("" or e.g. "A,B")
set -u
if [ "${SIDE_LEADER:-}" != 1 ]; then SIDE_LEADER=1 exec setsid bash "$0" "$@"; fi
SIDE=$(cd "$(dirname "$0")" && pwd); cd "$SIDE"; mkdir -p stamps logs
SIDE_GB=${SIDE_GB:-8}; SIDE_VMEM_GB=${SIDE_VMEM_GB:-16}; P29=${P29:-/workspace/p29}; P29_PAR=${P29_PAR:-30}
BENCH_LIMIT=${BENCH_LIMIT:-7}; GAL_WORK=${GAL_WORK:-/workspace/gal_run}; SKIP_STAGES=${SKIP_STAGES:-}
export S3_PATTERN=${S3_PATTERN:-'^[^ ]*python[0-9.]* ([^ ]+ )*[^ ]*gal_dns\.py --size doc80'}
S3_MODE=${S3_MODE:-stop}; WD_DT=${WD_DT:-5}   # S3_PATTERN: argv0 must be python (never a grep/shell line)
LOG=$SIDE/logs/side_$(date +%m%d_%H%M%S).log; ln -sfn "$LOG" "$SIDE/logs/side_latest.log"
exec > >(tee -a "$LOG") 2>&1
say() { echo "[side $(date +%T)] $*"; }
die() { say "ABORT: $*"; exit 1; }
skip() { case ",$SKIP_STAGES," in *",$1,"*) return 0;; esac; return 1; }
thr() { export OPENBLAS_NUM_THREADS=$1 OMP_NUM_THREADS=$1 MKL_NUM_THREADS=$1 BLIS_NUM_THREADS=$1 NUMEXPR_MAX_THREADS=$1; }
export MALLOC_ARENA_MAX=4
PGID=$(ps -o pgid= $$ | tr -d ' ')
[ "$PGID" = "$$" ] || die "not a process-group leader (pgid $PGID != pid $$); watchdog could not kill reliably"
echo "$PGID" > "$SIDE/side.pgid"; rm -f stamps/KILLED_mem
awk -v b="$BENCH_LIMIT" -v g="$SIDE_GB" "BEGIN{exit !(b+0 > 0 && b <= g)}" || die "BENCH_LIMIT=$BENCH_LIMIT > SIDE_GB=$SIDE_GB"
renice -n 10 -p $$ >/dev/null 2>&1 && say "nice 10 (children inherit); no CPU pinning" || say "WARNING: renice failed"
ulimit -v $((SIDE_VMEM_GB * 1048576)) && say "ulimit -v ${SIDE_VMEM_GB} GB per process" || die "ulimit -v failed"

# ---- watchdog: own session (not in PGID), measures the side group's RSS, pauses during S3, kills by -PGID
SIDE_GB=$SIDE_GB WD_DT=$WD_DT S3_MODE=$S3_MODE PGID=$PGID LOG=$LOG STAMPS=$SIDE/stamps setsid bash -c '
  w() { echo "[side watchdog $(date +%T)] $*" >> "$LOG"; }
  paused=0; lim=$(awk -v g="$SIDE_GB" "BEGIN{print int(g*1048576)}"); w "start: pgid $PGID cap ${SIDE_GB} GB RSS, S3 mode $S3_MODE (pattern: $S3_PATTERN)"
  while pgrep -g "$PGID" >/dev/null 2>&1; do
    rss=$(ps -o rss= -g "$PGID" 2>/dev/null | awk "{s+=\$1} END{print s+0}")
    if [ "$rss" -gt "$lim" ]; then
      w "side RSS $((rss / 1024)) MB > ${SIDE_GB} GB: kill -TERM -- -$PGID"; : > "$STAMPS/KILLED_mem"
      kill -CONT -- -"$PGID" 2>/dev/null; kill -TERM -- -"$PGID" 2>/dev/null; sleep 20
      pgrep -g "$PGID" >/dev/null && { w "still alive: kill -KILL -- -$PGID"; kill -KILL -- -"$PGID" 2>/dev/null; }
      exit 0
    fi
    if [ "$S3_MODE" = stop ]; then
      if pgrep -f -- "$S3_PATTERN" >/dev/null 2>&1; then
        [ $paused = 0 ] && { w "S3 DNS running: SIGSTOP side group"; kill -STOP -- -"$PGID"; paused=1; }
      elif [ $paused = 1 ]; then w "S3 DNS gone: SIGCONT side group"; kill -CONT -- -"$PGID"; paused=0; fi
    fi
    echo "$(date +%s) rss_mb=$((rss / 1024)) paused=$paused" > "$STAMPS/../watchdog.state"; sleep "$WD_DT"
  done; w "side group gone; watchdog exit"' < /dev/null >/dev/null 2>&1 &
say "side_run start; pid=pgid=$$ SIDE=$SIDE P29=$P29 GAL_WORK=$GAL_WORK log $LOG"
nproc; python3 -c "import flint, numpy; print('flint', flint.__version__, 'numpy', numpy.__version__)"

# ---------------------------------------------------------------- A: p29 bad-chunk rerun + merge
stageA() {
  [ -f "$P29/int_inv_arb.py" ] && [ -f "$P29/p29_logs2/jobs.txt" ] || { say "A: FAIL -- $P29/int_inv_arb.py or p29_logs2/jobs.txt missing"; return 1; }
  mkdir -p "$P29/pre_v27" && cp -n "$P29"/p29fix_*.py "$P29/pre_v27/" 2>/dev/null
  cp "$SIDE"/p29/p29fix_bessel.py "$SIDE"/p29/p29fix_diag.py "$SIDE"/p29/p29fix_merge.py "$P29/" || return 1
  ( cd "$P29" && FIX_SELFTEST=1 python3 p29fix_bessel.py ) || { say "A: p29fix SELFTEST FAILED"; return 1; }
  ( cd "$P29" && python3 p29fix_diag.py p29_logs2/jobs.txt p29_logs2 p29_logs_v27 --all ) || { say "A: diag failed"; return 1; }
  local N; N=$(grep -c . "$P29/p29_logs_v27/rerun_jobs.txt" || true); say "A: $N chunks to (re)run, -P $P29_PAR"
  ( cd "$P29" && xargs -P "$P29_PAR" -I{} bash -c "{}" < p29_logs_v27/rerun_jobs.txt ) || { say "A: some chunk exited non-zero"; return 1; }
  ( cd "$P29" && python3 p29fix_diag.py p29_logs_v27/rerun_jobs.txt p29_logs_v27 p29_logs_v27_chk | tail -1 )
  ( cd "$P29" && set -o pipefail && python3 p29fix_merge.py p29_logs_v27 | tee p29_logs_v27/MERGE.txt ) || { say "A: merge exited non-zero"; return 1; }
  grep -q "ALL FAMILIES OK" "$P29/p29_logs_v27/MERGE.txt" || { say "A: merge has FAIL lines (see $P29/p29_logs_v27/MERGE.txt)"; return 1; }
  say "A: merge ALL FAMILIES OK"
}
if ! skip A && [ ! -f stamps/p29.done ]; then
  say "A: p29 in $P29"; thr 1
  if stageA; then date > stamps/p29.done; else say "A: FAIL (no stamp)"; fi
fi

# ---------------------------------------------------------------- B: pod_bench at 16 threads
if ! skip B && [ ! -f stamps/bench.done ]; then
  say "B: pod_bench (16 threads, per-job LIMIT=$BENCH_LIMIT GB, side cap $SIDE_GB GB)"; thr 16
  [ -f "$SIDE/logs/bench.log" ] && mv "$SIDE/logs/bench.log" "$SIDE/logs/bench.log.$(date +%s)"   # fresh log: error grep sees this run only
  if ( cd "$SIDE/bench" && THREADS="1 16" CFGS="1x16 2x8" SKIP=mp LIMIT=$BENCH_LIMIT LOG="$SIDE/logs/bench.log" bash pod_bench.sh ); then
    if grep -q '"error"' "$SIDE/logs/bench.log" 2>/dev/null; then say "B: bench finished with job errors (no stamp)"
    else date > stamps/bench.done; fi
  else say "B: pod_bench exited non-zero (no stamp)"; fi
fi

# ---------------------------------------------------------------- C0: certified defect of the bundled real orbit pol_k16
if ! skip C0 && [ ! -f stamps/defect_pol.done ] && [ -f "$SIDE/pol_k16.npz" ]; then
  say "C0: certified defect of pol_k16 (16,10,48,16; |R| ~5e-11)"; thr 16
  if python3 -u "$SIDE/defect_run.py" "$SIDE/pol_k16.npz" "$SIDE/logs/pol_k16_defect.json" --gal "$SIDE/gal" --mchunk 4
  then date > stamps/defect_pol.done; else say "C0: defect_run FAILED (no stamp)"; fi
fi

# ---------------------------------------------------------------- C: certified defect of S2 K=16
if ! skip C && [ ! -f stamps/defect_s2.done ]; then
  say "C: waiting for $GAL_WORK/stamps/s2_k16.done"
  while [ ! -f "$GAL_WORK/stamps/s2_k16.done" ]; do sleep "${C_POLL:-300}"; done
  say "C: certified defect of $GAL_WORK/s2_k16.npz (NOTE: K=16 < the K>=28-33 route-P requirement, 147 §6)"; thr 16
  if python3 -u "$SIDE/defect_run.py" "$GAL_WORK/s2_k16.npz" "$SIDE/logs/s2_k16_defect.json" --gal "$SIDE/gal" --mchunk 4
  then date > stamps/defect_s2.done; else say "C: defect_run FAILED (no stamp)"; fi
fi
say "side_run done; stamps: $(ls stamps | tr '\n' ' ')"
