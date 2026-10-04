#!/usr/bin/env bash
# run_gal.sh -- pod driver for the Galerkin orbit x-bar (Re = GAL_RE, default 65).  Runbook: POD_RUNBOOK.md.
#
#   S0  DNS small      gal_dns 16,10 M=48 (workers <= 16) to the periodic orbit; output projected to K=8
#   S1  Newton polish  K=8 at 16,10,48,8 (seed = S0), then K=16 at 16,10,48,16 (seed = the K=8 root;
#                      gal_newton prolongs; DNS -> K=16 directly does NOT converge, API.md gal_newton v25)
#   S2  prolong        16,14,160:  (S2_DNS=1, default) short DNS re-equilibration --init from the S0 checkpoint,
#                      projected to K=8 -> Newton K=8 (16,14,160,8) -> Newton K=16 (16,14,160,16).
#                      (S2_DNS=0: Newton K=8 seeded by the S1 K=8 root, prolonged by gal_newton.)
#                      Each Newton step is preceded by `gal_pc.py memory SIZE 1 --mode oseen` + the Krylov model;
#                      abort (exit 12) if that exceeds MEMCAP_GB (55; pod cgroup 71 GB).
#   Every DNS stage (S0/S2/S3) is preceded by gal_dns.dns_memory_gb(LAYOUT,M, workers) (per-m LU + shared state +
#                      workers; conservative ~2x); abort (exit 12) if > MEMCAP_GB.
#   S3  (optional, GAL_S3=1)  production DNS on the doc80 layout (29 elems incl. lift, p <= 64), M = S3_M (603;
#                      S3_M=270 for the reduced run), K = S3_K, --init from the S2 DNS checkpoint; writes the
#                      projected x-bar + gal_core residual report (--verify S3_VERIFY).  NO Newton at S3: the
#                      factorised oseen PC is TB-scale at doc80 (API.md gal_pc VERDICT); x-bar is DNS-projected only.
#   gal_checks after every Newton stage (informational: drag, St, residual by k-band, Fix(S), memory, probe, decay).
#
# Resumable: each finished sub-stage writes $WORK/stamps/<name>.done and is skipped on rerun; an interrupted
# DNS/Newton resumes from its own checkpoint (dns*_ck.npz / s*_k*.npz) when the same command is rerun.
# Logs: $WORK/logs/<name>.log per sub-stage, $WORK/run_gal.log = driver log + final SUMMARY block.
#
# Exit codes: 0 all requested stages done | 1 bad setup | 10 DNS crashed | 11 DNS not saturated by t_end (rerun:
#   resumes) | 12 memory pre-check (Newton or DNS) > MEMCAP_GB | 20+r gal_newton exit r (21 maxit, 22 stall, 23 memory guard,
#   24 PC unavailable, 25 continuation, 26 refuse resume/bad input, 27 signal, 28 wall time) | 30 run_gal killed.
#
# Environment (all optional): ZONE (r_d,M_in,M_out -> GAL_ZONE for gal_newton only; ZONE_SPEC v93)  WORK (./gal_run)  PYTHON (python3)  GAL_RE (65)  MEMCAP_GB (55)  PC_CAP_GB (45)
#   STAGES ("0 1 2", "3" added by GAL_S3=1)  S2_DNS (1)  NCORES (nproc)  NEWTON_THREADS (min(NCORES,64))
#   DNS_WORKERS (8)  DNS_THREADS (NCORES/workers; clamped so workers x threads <= NCORES)  GMRES_RESTART (300)  DEFL_K (60)
#   S0: S0_LAYOUT (16,10) S0_M (48) S0_DT (0.005) S0_TEND (2500) S0_SAT (1e-6)
#   S1: S1_SIZE (16,10,48) MAXIT1 (30) TOL1 (1e-10)
#   S2: S2_LAYOUT (16,14) S2_M (160) S2_DT (2.5e-3) S2_RELAX (400) S2_SAT (1e-5) S2_WORKERS (32) MAXIT2 (30) TOL2 (1e-10)
#   S3: S3_LAYOUT (doc80) S3_M (603) S3_K (25) S3_DT (7e-4) S3_RELAX (400) S3_SAT (1e-5) S3_WORKERS (120)
#       S3_THREADS (NCORES/S3_WORKERS) S3_VERIFY (4,24)
#   CHECK_ARGS extra gal_checks flags (default: St/C_d windows around the validated 16,10 orbit)
#   GAL_SMOKE=1: tiny sizes / short t_end for a sandbox end-to-end logic test (NOT a physics result)
set -u -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export GAL_RE="${GAL_RE:-65}"
ZONE="${ZONE:-}"; [ "$ZONE" = 0 ] && ZONE=; unset GAL_ZONE   # v93 ZONE_SPEC sec.7: GAL_ZONE only for gal_newton (DNS refuses it)
if [ "${GAL_SMOKE:-0}" = 1 ]; then       # tiny end-to-end logic test (sandbox, ~5-10 min on 2 cores)
  : "${WORK:=$PWD/gal_smoke}" "${S0_LAYOUT:=8,6}" "${S0_M:=8}" "${S0_DT:=0.02}" "${S0_TEND:=800}" "${S0_SAT:=2e-2}"
  : "${S1_SIZE:=8,6,8}" "${K_LO:=2}" "${K_HI:=3}" "${S2_LAYOUT:=8,7}" "${S2_M:=10}" "${S2_DT:=0.02}"
  : "${S2_RELAX:=200}" "${S2_SAT:=5e-2}" "${S3_LAYOUT:=doc80_small}" "${S3_M:=10}" "${S3_K:=3}" "${S3_DT:=0.01}"
  : "${SAT_T_TOL:=0}" "${S3_RELAX:=200}" "${S3_SAT:=5e-2}" "${S3_WORKERS:=0}" "${S3_VERIFY:=full}" "${DNS_WORKERS:=0}"
  : "${MEMCAP_GB:=6}" "${PC_CAP_GB:=4}" "${NEWTON_THREADS:=2}" "${TOL1:=1e-9}" "${TOL2:=1e-9}" "${NPER:=3}"
  : "${CHECK_ARGS:=--dM 2 --dK 1 --dp 1}"
fi
WORK="${WORK:-$PWD/gal_run}"; mkdir -p "$WORK/stamps" "$WORK/logs"; WORK="$(cd "$WORK" && pwd)"
PY="${PYTHON:-python3}"
MEMCAP_GB="${MEMCAP_GB:-55}"; PC_CAP_GB="${PC_CAP_GB:-45}"
NCORES="${NCORES:-$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)}"   # nproc honours OMP_NUM_THREADS: strip it
# Newton is ONE process: give it the machine (capped at 64; GMRES CGS2 gemv / SuperLU / Woodbury are BLAS-bound)
NEWTON_THREADS="${NEWTON_THREADS:-$(( NCORES < 64 ? NCORES : 64 ))}"
DNS_WORKERS="${DNS_WORKERS:-8}"; DNS_THREADS="${DNS_THREADS:-}"
GMRES_RESTART="${GMRES_RESTART:-300}"; DEFL_K="${DEFL_K:-60}"   # passed to gal_newton AND used by the memory model
# DNS threads per worker: workers x threads <= cores (explicit value is clamped too)
dns_threads() {  # workers requested -> threads
  local w=$1 t=$2 c; [ "$w" -gt 0 ] || w=1; c=$(( NCORES / w )); [ "$c" -ge 1 ] || c=1
  [ -n "$t" ] || t=$c; [ "$t" -le "$c" ] || t=$c; echo "$t"
}
K_LO="${K_LO:-8}"; K_HI="${K_HI:-16}"; NPER="${NPER:-4}"
S0_LAYOUT="${S0_LAYOUT:-16,10}"; S0_M="${S0_M:-48}"; S0_DT="${S0_DT:-0.005}"; S0_TEND="${S0_TEND:-2500}"
S0_SAT="${S0_SAT:-1e-6}"
S1_SIZE="${S1_SIZE:-16,10,48}"; MAXIT1="${MAXIT1:-30}"; TOL1="${TOL1:-1e-10}"
S2_DNS="${S2_DNS:-1}"; [ "${GAL_SMOKE:-0}" = 1 ] || S2_WORKERS="${S2_WORKERS:-32}"; S2_LAYOUT="${S2_LAYOUT:-16,14}"; S2_M="${S2_M:-160}"; S2_DT="${S2_DT:-2.5e-3}"
S2_RELAX="${S2_RELAX:-400}"; S2_SAT="${S2_SAT:-1e-4}"; MAXIT2="${MAXIT2:-30}"; TOL2="${TOL2:-1e-10}"
S3_LAYOUT="${S3_LAYOUT:-doc80}"; S3_M="${S3_M:-603}"; S3_K="${S3_K:-25}"; S3_DT="${S3_DT:-7e-4}"
S3_RELAX="${S3_RELAX:-400}"; S3_SAT="${S3_SAT:-1e-4}"; S3_WORKERS="${S3_WORKERS:-120}"; S3_THREADS="${S3_THREADS:-}"
S3_VERIFY="${S3_VERIFY:-4,24}"
CHECK_ARGS="${CHECK_ARGS:---st-win 0.135,0.150 --st-tol 0 --drag-win 1.30,1.50 --drag-tol 0}"   # branch sanity window, see 252; Williamson fits 0.139/0.141, R=100 0.1405, R=200 <deg14>. Not a resolution test.
STAGES="${STAGES:-0 1 2$([ "${GAL_S3:-0}" = 1 ] && echo ' 3')}"
S2_SIZE="$S2_LAYOUT,$S2_M"
# threads: env default 1 for the driver helpers and as the no-threadpoolctl fallback for forked DNS workers;
# every stage gets an explicit --threads (gal_newton re-exports its own count before importing numpy)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
       OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" PYTHONUNBUFFERED=1
LOG="$WORK/run_gal.log"
T0=$(date +%s); STATUS="FAIL"; STAGE="init"; LAST=""; CHK=""; CHILD=""; RC=0

say() { echo "[run_gal $(date '+%F %T')] $*" | tee -a "$LOG"; }
has() { case " $STAGES " in *" $1 "*) return 0;; esac; return 1; }
done_() { [ -f "$WORK/stamps/$1.done" ]; }
stamp() { date '+%F %T' > "$WORK/stamps/$1.done"; }

summary() {
  local dt=$(( $(date +%s) - T0 )) f res=""
  for f in s1_k8 s1_k16 s2_k8 s2_k16; do
    [ -f "$WORK/$f.npz" ] || continue
    res+=$'\n'"  $(cd "$HERE" && $PY - "$WORK/$f.npz" 2>/dev/null <<'EOF'
import sys, json, numpy as np
z = np.load(sys.argv[1]); m = json.loads(str(z["meta"])); x = z["x"]; s = m["size"]
sz = m.get("size_spec") or (s.get("spec") if isinstance(s, dict) else None) or (",".join(str(s[k]) for k in ("elems", "p", "M", "K")) if isinstance(s, dict) else s)
print("%-7s %-13s it=%-3s |R|=%.3e conv=%s Omega=%.10f St=%.8f" % (sys.argv[1].rsplit("/", 1)[-1][:-4], sz,
      m.get("it"), m.get("res", float("nan")), m.get("converged_final", False), x[-1], x[-1] / np.pi))
EOF
)"
  done
  for f in s0_dns s2_dns s3_dns; do
    [ -f "$WORK/$f.npz" ] || continue
    res+=$'\n'"  $(cd "$HERE" && $PY - "$WORK/$f.npz" 2>/dev/null <<'EOF'
import sys, json, numpy as np
z = np.load(sys.argv[1]); m = json.loads(str(z["meta"])); s = m["size"]
sz = m.get("size_spec") or (s.get("spec") if isinstance(s, dict) else None) or (",".join(str(s[k]) for k in ("elems", "p", "M", "K")) if isinstance(s, dict) else s)
print("%-7s %-13s layout=%s DNS-projected Omega=%.10f St=%.8f Cd(mean)=%s" % (sys.argv[1].rsplit("/", 1)[-1][:-4],
      sz, m.get("layout"), m["Omega"], m["St"], ("%.6f" % m["D"]) if "D" in m else "n/a"))
EOF
)"
  done
  if [ -f "$WORK/logs/s3_dns.log" ]; then
    local r3; r3=$(grep -A1 'residual on the DNS basis' "$WORK/logs/s3_dns.log" | grep -m1 '|R| total' | sed 's/^\[dns\] *//')
    [ -n "$r3" ] && res+=$'\n'"  s3 residual, DNS basis (no lift): $r3"
    res+=$'\n'"  s3 residual, output basis: $(grep -A1 'residual of the OUTPUT' "$WORK/logs/s3_dns.log" | grep -m1 '|R| total' | sed 's/^\[dns\] *//')"
  fi
  local g CHKALL=""
  for g in s1_k8 s1_k16 s2_k8 s2_k16; do
    f="$WORK/logs/checks_$g.log"; [ -f "$f" ] || continue
    if grep -q Traceback "$f"; then CHKALL+=" $g:CRASH"; elif grep -q '=> GO' "$f"; then CHKALL+=" $g:GO"
    else CHKALL+=" $g:NO-GO($(sed -n '/GAL_CHECKS SUMMARY/,$p' "$f" | grep -c '^  FAIL')f)"; fi
  done
  cat <<EOF | tee -a "$LOG"
==================== run_gal SUMMARY ====================
status   : $STATUS  exit $RC  (stage: $STAGE)${LAST:+  -- $LAST}
stages   : [$STAGES]  smoke=${GAL_SMOKE:-0}  Re=$GAL_RE  memcap ${MEMCAP_GB} GB  S2_DNS=$S2_DNS
done     : $(ls "$WORK/stamps" 2>/dev/null | sed 's/\.done//' | tr '\n' ' ')
checks   :${CHKALL:- none}   (informational)
results  :${res:- none}
note     : S3 (if run) is DNS-projected only -- no Newton at doc80 (PC is TB-scale)
files    : $WORK/*.npz  logs $WORK/logs/  driver log $LOG
wall     : ${dt} s ($(( dt / 3600 ))h$(( dt % 3600 / 60 ))m)
=========================================================
EOF
}
die() { RC="$1"; shift; LAST="$*"; say "STOP at '$STAGE' (exit $RC): $*"; summary; exit "$RC"; }
on_sig() {
  [ -n "$CHILD" ] && kill -TERM "$CHILD" 2>/dev/null && wait "$CHILD" 2>/dev/null
  die 30 "run_gal received a signal (child checkpointed; rerun the same command to resume)"
}
trap on_sig INT TERM HUP

# run a python step in the background (so signals reach run_gal), log to $1, return its exit code
run_py() {
  local log="$1"; shift
  echo "### $(date '+%F %T') $*" >>"$log"
  (cd "$HERE" && exec "$@") >>"$log" 2>&1 &
  CHILD=$!; wait "$CHILD"; local rc=$?; CHILD=""; return $rc
}

ck_time() {  # simulated time t stored in a gal_dns checkpoint
  $PY -c "import sys,json,numpy as np; print(json.loads(str(np.load(sys.argv[1])['meta']))['t'])" "$1"
}

dns() {  # name layout M K dt t_end t_min sat workers threads init verify
  local name=$1 lay=$2 M=$3 K=$4 dt=$5 tend=$6 tmin=$7 sat=$8 wk=$9 th=${10} init=${11} ver=${12}
  local log="$WORK/logs/$name.log" args=()
  th=$(dns_threads "$wk" "$th")
  dns_memcheck "$name" "$lay,$M" "$wk" "$K"
  [ -n "$init" ] && args+=(--init "$init")
  [ "$wk" -gt 0 ] && args+=(--workers "$wk")
  say "$name: gal_dns --size $lay --M $M --K $K dt=$dt t_end=$tend t_min=$tmin sat_tol=$sat workers=$wk threads=$th${init:+ init=${init##*/}}  (log $log)"
  run_py "$log" $PY gal_dns.py --size "$lay" --M "$M" --K "$K" --Re "$GAL_RE" --dt "$dt" --tend "$tend" \
      --t_min "$tmin" --sat_tol "$sat" --sat_T_tol "${SAT_T_TOL:-1e-5}" --nper "$NPER" --rowb-dt --threads "$th" "${args[@]}" \
      --resume "$WORK/${name}_ck.npz" --out "$WORK/$name.npz" --verify "$ver"
  local rc=$?
  grep -E "fit: T=|\|R\| total" "$log" | tail -3 | sed 's/^/    /' | tee -a "$LOG"
  case $rc in
    0) stamp "$name";;
    2) die 11 "$name not saturated by t_end=$tend (rerun: resumes from ${name}_ck.npz; raise the RELAX/TEND var if it persists)";;
    *) die 10 "$name: gal_dns exited $rc ($(grep -E 'Error|Exception' "$log" | tail -1))";;
  esac
}

dns_memcheck() {  # name layout,M workers K -> abort (exit 12) if gal_dns.dns_memory_gb > MEMCAP_GB
  local gb
  gb=$(cd "$HERE" && $PY -c "import sys,gal_dns as g; print('%.2f' % g.dns_memory_gb(sys.argv[1], int(sys.argv[2]), K=int(sys.argv[3])))" "$2" "$3" "$4" 2>&1 | tail -1)
  awk -v g="$gb" 'BEGIN{exit !(g+0 == g && g > 0)}' || die 12 "$1: DNS memory model failed for $2 workers=$3: $gb"
  say "DNS memory pre-check $1 ($2, workers $3, K $4): ~${gb} GB (cap ${MEMCAP_GB})"
  awk -v t="$gb" -v c="$MEMCAP_GB" 'BEGIN{exit !(t > c)}' && die 12 "$1: modelled DNS ${gb} GB > MEMCAP_GB ${MEMCAP_GB} ($2, workers $3): NOT starting DNS (lower the workers or M)"
  return 0
}

memcheck() {  # size -> abort if PC + Krylov model > MEMCAP_GB
  local out gb L tot
  out=$(cd "$HERE" && GAL_ZONE="$ZONE" $PY gal_pc.py memory "$1" 1 --mode oseen --cap "$PC_CAP_GB" 2>&1); local rc=$?
  gb=$(echo "$out" | head -1); L=$(echo "$out" | grep -o 'L=[0-9]*' | head -1 | cut -d= -f2)
  [ -n "$L" ] || die 12 "gal_pc memory $1 failed: $(echo "$out" | tail -2)"
  # Krylov: 8 n (restart + 13 + 4 defl_k), same GMRES_RESTART/DEFL_K passed to gal_newton; + ~2 GB residual/Jacobian work
  tot=$(awk -v g="$gb" -v n="$L" -v r="$GMRES_RESTART" -v k="$DEFL_K" 'BEGIN{printf "%.1f", g + 8*n*(r+13+4*k)/2^30 + 2}')
  say "memory pre-check $1: oseen PC ${gb} GB (cap PC_CAP_GB=$PC_CAP_GB, rc $rc) + Krylov -> total ~${tot} GB (cap ${MEMCAP_GB})"
  [ "$rc" -eq 0 ] || die 12 "oseen PC model ${gb} GB > PC_CAP_GB ${PC_CAP_GB} at $1: NOT starting Newton"
  awk -v t="$tot" -v c="$MEMCAP_GB" 'BEGIN{exit !(t > c)}' && die 12 "modelled ${tot} GB > MEMCAP_GB ${MEMCAP_GB} at $1: NOT starting Newton"
  return 0
}

checks() {  # name ckpt tol
  local log="$WORK/logs/checks_$1.log"
  (cd "$HERE" && env -u GAL_PC_MODE GAL_PC_CAP_GB=4 OMP_NUM_THREADS="$NEWTON_THREADS" OPENBLAS_NUM_THREADS="$NEWTON_THREADS" MKL_NUM_THREADS="$NEWTON_THREADS" $PY gal_checks.py "$2" --res-tol "$3" $CHECK_ARGS) >"$log" 2>&1
  local rc=$? v
  if grep -q Traceback "$log"; then v=CRASH; elif [ $rc -eq 0 ]; then v=GO; else v="NO-GO($(grep -c '^  FAIL' "$log") fail)"; fi
  CHK+=" $1:$v"
  sed -n '/GAL_CHECKS SUMMARY/,$p' "$log" | sed 's/^/    /' | tee -a "$LOG" >/dev/null
  say "gal_checks $1 -> $v   $(grep -m1 'INFO  (g)' "$log" | sed 's/  */ /g')"
  return 0   # informational
}

newton() {  # name seed size maxit tol
  local name=$1 seed=$2 size=$3 log="$WORK/logs/$1.log"
  [ -f "$seed" ] || die 1 "$name: seed $seed missing (earlier stage not run?)"
  memcheck "$size"
  say "$name: gal_newton --size $size --seed ${seed##*/} tol=$5 maxit=$4 threads=$NEWTON_THREADS  (log $log)"
  GAL_ZONE="$ZONE" GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB="$PC_CAP_GB" run_py "$log" $PY gal_newton.py --seed "$seed" \
      --size "$size" --out "$WORK/$name.npz" --maxit "$4" --tol "$5" --memcap "$MEMCAP_GB" --threads "$NEWTON_THREADS" \
      --gmres-restart "$GMRES_RESTART" --defl-k "$DEFL_K"
  local rc=$?
  grep '^\[Re=' "$log" | tail -2 | cut -c1-230 | sed 's/^/    /' | tee -a "$LOG"
  case $rc in
    0) ;;
    3) die 23 "$name: memory guard/pre-flight (exit 3) -- lower the size or raise MEMCAP_GB; checkpoint $WORK/$name.npz";;
    4) die 24 "$name: preconditioner unavailable (exit 4; GAL_PC_MODE=oseen, PC_CAP_GB=$PC_CAP_GB) -- $(grep -m1 'ABORT' "$log" | cut -c1-200)";;
    5) die 25 "$name: continuation failed (exit 5); converged states in $WORK/$name.Re*.npz";;
    6) die 26 "$name: bad input / refused resume (exit 6): $(grep -m1 -E 'refuse|bad input' "$log" | cut -c1-200)";;
    7) die 27 "$name: gal_newton got a signal (exit 7) -- RESUMABLE: rerun the same command";;
    8) die 28 "$name: wall-time budget (exit 8) -- RESUMABLE: rerun the same command";;
    *) die $((20 + rc)) "$name: gal_newton exit $rc ($(tail -1 "$log" | cut -c1-200)); checkpoint $WORK/$name.npz";;
  esac
  stamp "$name"
  checks "$name" "$WORK/$name.npz" "$(awk -v t="$5" 'BEGIN{print 10*t}')"
}

say "start: stages [$STAGES] smoke=${GAL_SMOKE:-0} work=$WORK host=$(hostname) ncores=$NCORES newton_threads=$NEWTON_THREADS memcap=${MEMCAP_GB}GB"
cd "$HERE" || die 1 "cannot cd $HERE"

# ---------------- S0: small DNS -> periodic orbit, projected to K_LO
if has 0; then
  STAGE="S0 dns $S0_LAYOUT M=$S0_M"
  done_ s0_dns && say "S0 done (stamp)" || \
    dns s0_dns "$S0_LAYOUT" "$S0_M" "$K_LO" "$S0_DT" "$S0_TEND" 0 "$S0_SAT" "$DNS_WORKERS" "$DNS_THREADS" "" full
fi
# ---------------- S1: Newton polish K_LO -> K_HI
if has 1; then
  STAGE="S1 newton $S1_SIZE,$K_LO"
  done_ s1_k8 && say "s1_k8 done (stamp)" || newton s1_k8 "$WORK/s0_dns.npz" "$S1_SIZE,$K_LO" "$MAXIT1" "$TOL1"
  STAGE="S1 newton $S1_SIZE,$K_HI"
  done_ s1_k16 && say "s1_k16 done (stamp)" || newton s1_k16 "$WORK/s1_k8.npz" "$S1_SIZE,$K_HI" "$MAXIT1" "$TOL1"
fi
# ---------------- S2: prolong to S2_SIZE, (DNS re-equilibration), Newton K_LO -> K_HI
if has 2; then
  S2SEED="$WORK/s1_k8.npz"
  if [ "$S2_DNS" = 1 ]; then
    STAGE="S2 dns $S2_LAYOUT M=$S2_M"
    if ! done_ s2_dns; then
      [ -f "$WORK/s0_dns_ck.npz" ] || die 1 "S2 DNS needs $WORK/s0_dns_ck.npz (run S0)"
      t1=$(ck_time "$WORK/s0_dns_ck.npz"); tb=$(awk -v t="$t1" 'BEGIN{printf "%.3f", t}')
      # absolute times: relax S2_RELAX units after the prolongation, no saturation test in the first 60
      dns s2_dns "$S2_LAYOUT" "$S2_M" "$K_LO" "$S2_DT" "$(awk -v t="$t1" -v r="$S2_RELAX" 'BEGIN{print t+r}')" \
          "$(awk -v t="$t1" -v r="$S2_RELAX" 'BEGIN{print t+(r<200?r/4:60)}')" "$S2_SAT" "${S2_WORKERS:-$DNS_WORKERS}" "$DNS_THREADS" \
          "$WORK/s0_dns_ck.npz" full
    else say "s2_dns done (stamp)"; fi
    S2SEED="$WORK/s2_dns.npz"
  fi
  STAGE="S2 newton $S2_SIZE,$K_LO"
  done_ s2_k8 && say "s2_k8 done (stamp)" || newton s2_k8 "$S2SEED" "$S2_SIZE,$K_LO" "$MAXIT2" "$TOL2"
  STAGE="S2 newton $S2_SIZE,$K_HI"
  done_ s2_k16 && say "s2_k16 done (stamp)" || newton s2_k16 "$WORK/s2_k8.npz" "$S2_SIZE,$K_HI" "$MAXIT2" "$TOL2"
fi
# ---------------- S3: production DNS on doc80 (projected x-bar + residual report; NO Newton)
if has 3; then
  STAGE="S3 dns $S3_LAYOUT M=$S3_M K=$S3_K"
  if ! done_ s3_dns; then
    INIT="$WORK/s2_dns_ck.npz"; [ -f "$INIT" ] || INIT="$WORK/s0_dns_ck.npz"
    [ -f "$INIT" ] || die 1 "S3 needs a DNS checkpoint (s2_dns_ck.npz or s0_dns_ck.npz)"
    t2=$(ck_time "$INIT")
    say "S3: NO Newton at $S3_LAYOUT (factorised PC is TB-scale); output = DNS-projected x-bar + gal_core residual"
    dns s3_dns "$S3_LAYOUT" "$S3_M" "$S3_K" "$S3_DT" "$(awk -v t="$t2" -v r="$S3_RELAX" 'BEGIN{print t+r}')" \
        "$(awk -v t="$t2" -v r="$S3_RELAX" 'BEGIN{print t+(r<200?r/4:60)}')" "$S3_SAT" "$S3_WORKERS" "$S3_THREADS" \
        "$INIT" "$S3_VERIFY"
  else say "s3_dns done (stamp)"; fi
fi
STATUS="PASS"; STAGE="done"; RC=0
summary
exit 0
