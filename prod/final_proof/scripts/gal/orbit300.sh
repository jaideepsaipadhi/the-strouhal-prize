#!/bin/bash
# orbit300.sh -- one-shot R0=300 orbit: DNS to saturation (auto-extend) -> fit K=8 -> Newton 23,14,128,8.
# Boundary convention: DTN everywhere (DNS-compatible; avoids the 0F m=0 reflection defect, doc 306; costs ~5% in c1).
# Usage: nohup bash orbit300.sh > /workspace/orbit300.out 2>&1 &      then: tail -3 /workspace/orbit300.out
cd "$(dirname "$0")"
export GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GAL_THREADS=1
W=${W:-/workspace}; LAY=${LAY:-23,14}; MM=${MM:-128}; KK=${KK:-8}; WK=${WK:-14}; PCP=${PCP:-9}; TES=${TES:-"900 1300 1700 2100 2500"}; SEED=$W/R300_dns_${LAY/,/_}_${MM}_${KK}.npz; OUT=$W/R300_orbit_${LAY/,/_}_${MM}_${KK}.npz
say() { echo "[orbit300 $(date +%H:%M)] $*"; }

# 1) DNS: extend until the period-return defect < 2e-3 (max t = last of TES).  v66: gal_dns.py resumes a
#    completed checkpoint with a larger --t_end by integrating on and re-measuring the period after the resume.
CK=$W/dns300_ck.npz
DNS() { python3 -u gal_dns.py --layout $LAY --M $MM --Re 65 --dt 2.5e-3 --t_end $1 --t_min $2 --K $KK \
    --workers $WK --checkpoint $CK --ck_every 2000 --out $SEED > $3 2>&1; }
getD() { grep -o "return defect[^=]*= [0-9.e+-]*" $1 2>/dev/null | tail -1 | awk '{print $NF}'; }
small() { [ -n "$1" ] && python3 -c "import sys; sys.exit(0 if float('$1')<2e-3 else 1)"; }
T0=0
[ -f $CK ] && T0=$(python3 -c "import numpy as np,json; print(int(json.loads(str(np.load('$CK')['meta']))['t']))")
D=
if [ -f $CK ]; then   # refit the existing checkpoint without advancing (t_end = its t): cheap defect check
  say "checkpoint at t=$T0: refit-only check"
  DNS $T0 0 $W/dns300_refit.log; D=$(getD $W/dns300_refit.log)
  say "existing: return defect=${D:-none}  $(grep 'fit:' $W/dns300_refit.log | tail -1)"
fi
if small "$D"; then say "defect already < 2e-3: skipping DNS extension"
else
  for TE in $TES; do
    [ $TE -le $T0 ] && continue
    say "DNS to t=$TE"
    DNS $TE $((TE-400)) $W/dns300_t$TE.log; RC=$?
    D=$(getD $W/dns300_t$TE.log)
    say "t=$TE exit $RC return defect=${D:-none}  $(grep 'fit:' $W/dns300_t$TE.log | tail -1)"
    small "$D" && break
  done
  small "$D" || say "WARNING: defect ${D:-none} still >= 2e-3 at the last t_end; Newton from best available seed"
fi
[ -f $SEED ] || { say "FAIL: no DNS seed"; exit 1; }

# 2) Newton at K=8
export GAL_PC_PROCS=$PCP GAL_ETA_MAX=1e-2 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=55
say "Newton 23,14,128,8 from $SEED"
python3 -u gal_newton.py --seed $SEED --size $LAY,$MM,$KK --out $OUT --maxit 12 > $W/R300_orbit_newton.log 2>&1
RC=$?
grep -E "^\[Re=65 it" $W/R300_orbit_newton.log | cut -c1-140
if [ $RC -ne 0 ]; then
  say "NEWTON FAILED / NOT CONVERGED: exit $RC (see $W/R300_orbit_newton.log tail below); $OUT not a converged orbit"
  tail -5 $W/R300_orbit_newton.log
  exit $RC
fi
say "Newton converged (exit 0) -> $OUT"
