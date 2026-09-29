#!/usr/bin/env bash
# remeasure_pod.sh — re-measure EVERY orbit-derived number in the docs/ledger on a new (radially dealiased) orbit.
# 53_HOUSEKEEPING §3 lists the numbers, where they are cited, and their old N72/N96 values.
#
# usage (ON THE POD, cwd = /workspace/rdeal, which holds the rdeal-patched spec_core.py + spec_pc.py + spec_newton.py + omann.py):
#   cd /workspace/rdeal && bash remeasure_pod.sh ORBIT.npy N K  [2>&1 | tee remeasure_N${N}.log]
# optional env:
#   NP=...          angular points (default N+1)
#   FFDIR=...       FreeFEM snapshot dir for the wall arbiter (ff_wall_harm.py); FFTAG (default D)
#   ORBIT_B=... NB=...  a second rdeal orbit (e.g. N96 vs N72) for wall_diag.py (dropped-wall-Poisson + near-null test)
#   OMEGA=0.42      Omega endpoint for q/k_w/drift2 (default 0.42)
#   SKIP_DRIFT2=1   skip the drift2_thresh re-run (3-5 min)
# Files that must be on the pod in /workspace/rdeal (copy from final_proof/):
#   cert/tau_wiener.py  scripts/decay.py  scripts/where_tail.py  scripts/ff_wall_harm.py  scripts/wall_diag.py
#   scripts/resprobe_lite.py  scripts/drift2_bound.py  scripts/drift2_thresh.py  scripts/gw_cw.py  scripts/remeasure_pod.sh
# BUNDLE (sandbox, from final_proof/):
#   tar czf - -C cert tau_wiener.py -C ../scripts decay.py where_tail.py ff_wall_harm.py wall_diag.py resprobe_lite.py \
#       drift2_bound.py drift2_thresh.py rdeal_patch.py gw_cw.py remeasure_pod.sh | base64 -w0 > /tmp/remeasure_bundle.b64
#   (paste into the pod:)  cd /workspace/rdeal && base64 -d > b.tgz <<'EOF' ... EOF && tar xzf b.tgz
#   drift2_thresh.py imports drift2_bound.py (same dir). wall_diag.py also needs spec_newton.py (already on the pod).
# NOT covered (see 53_HOUSEKEEPING §3): 47's per-element G_tot / Delta U_theta (M9 gives global and r<=1.5 sups only); rho_BJ / DEF-m (P10-1 rho_k_measure.py, ~9-26 GB, run alone); d2_majorant on the fixed operator.
#   (scripts/rdeal_patch.py already applied to spec_core.py there; this script checks the RDEALIAS marker.)
# Runtimes at N96/K8 (estimates from the sandbox/pod history; all single-core, memory < 4 GB):
#   decay ~10 s | tau_wiener ~1 s | where_tail ~5 s | resprobe_lite 4 probes ~2-6 min | ff_wall_harm ~30 s
#   wall_diag ~5-15 min (Jacobian near-null test) | drift2_thresh ~4-6 min | gw_cw ~1-3 min (< 2 GB).  Total ~15-35 min.
set -u
ORB=${1:?ORBIT.npy}; N=${2:?N}; K=${3:?K}; NP=${NP:-$((N+1))}; OM=${OMEGA:-0.42}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}; ulimit -v 250000000 2>/dev/null || true
cd /workspace/rdeal 2>/dev/null || echo "WARNING: not in /workspace/rdeal (cwd $(pwd))"
grep -q RDEALIAS spec_core.py || { echo "FATAL: spec_core.py in $(pwd) is NOT rdeal-patched (run: python3 rdeal_patch.py spec_core.py)"; exit 1; }
hdr(){ echo; echo "=================== $* ($(date +%T))"; }
echo "remeasure: orbit=$ORB N=$N Np=$NP K=$K Omega=$OM  spec_core=$(pwd)/spec_core.py (rdeal)"
echo "OLD values for comparison: N72 St 0.139474 drag 1.36235 | N96 St 0.13970533 drag 1.36746872"
echo "  ||tau||_A 12.46 (N72) / 11.22 (N96); ||d_th tau||_A 65.7 / 44.0; rho 0.24-0.38/harmonic; K(1e-12) 22-29"
echo "  wall |om_k| k=1..4: N72 .305/.288/.174/.083  N96 .305/.027/.117/.073  FreeFEM .330/1.2e-2/5.9e-4/2e-5"

hdr "M1 St, drag, time/angular/radial decay (decay.py)  [ledger v8-v10: St, drag, rho, K, Np, N]"
python3 -u decay.py "$ORB" "$N" "$K" "$NP"

hdr "M2 ||tau||_A, ||d_theta tau||_A, sup|tau| (cert/tau_wiener.py, rho=1)  [ledger v9/v10; 30 §5; 40 G_A]"
python3 -u tau_wiener.py "$ORB" "$N" "$NP" "$K" 1.0 | tee tau_wiener_N${N}.out

hdr "M3 k_w from 30 (d): q(K) <= [4.36 T + 10.2 dT/s_K]/(K Om) <= 1/2 (C2 terms omitted, <= 1.5 C2/(s_K T) rel.)"
python3 - "$OM" <<'PY'
import re, sys, math
OM = float(sys.argv[1]); nu = 2/65
s = open([f for f in __import__('glob').glob('tau_wiener_N*.out')][-1]).read()
T = float(re.search(r"\|\|tau\|\|_A\s*=\s*([0-9.eE+-]+)", s).group(1)); dT = float(re.search(r"d_theta tau\|\|_A\s*=\s*([0-9.eE+-]+)", s).group(1))
q = lambda K: (4.36*T + 10.2*dT/math.sqrt(K*OM/nu))/(K*OM)
K = 1
while q(K) > 0.5: K += 1
print("  ||tau||_A = %.4f  ||d_th tau||_A = %.4f  ->  k_w(1/2) = %d at Omega = %.2f  (old: 290-310 from N72; 30 table 198/392 at 10/20)" % (T, dT, K, OM))
print("  mbar = ||d_th tau||_A/||tau||_A = %.3f  (old 5.3 N72 / 3.9 N96; 33 §1 uses it)" % (dT/T))
print("  G_A (40's proxy = ||tau||_A) = %.4f   [40's true datum G_A = Wiener sum of sup_{r>=1}|grad U_j| has NO script yet]" % T)
open('GA_new.txt', 'w').write("%.6f\n" % T)
PY

hdr "M4 street / wall spectral tails (where_tail.py)  [ledger v9 R0, v10 street bands, 33 §1 12% wall tail]"
python3 -u where_tail.py "$ORB" "$N" "$K"

hdr "M5 resprobe: wall |om_k|, wall Poisson residual under N/Np/K refinement  [ledger v11 table, v13 pass criteria]"
python3 -u resprobe_lite.py "$ORB" "$N" "$K" "$N,$NP,$K" "$((4*N/3)),$NP,$K" "$N,$((4*N/3+1)),$K" "$N,$NP,$((2*K))"
echo "PASS criteria (02 v13): k=3 wall Poisson residual <~ 1e-2 at the refined N; wall |om_k|, k>=2, toward FreeFEM; St/drag shift small"

if [ -n "${FFDIR:-}" ]; then
  hdr "M6 FreeFEM arbiter at this N (ff_wall_harm.py)"
  python3 -u ff_wall_harm.py "$FFDIR" "${FFTAG:-D}" "$N" "$K"
else echo; echo "(M6 skipped: set FFDIR to rerun the FreeFEM wall arbiter at N=$N)"; fi

if [ -n "${ORBIT_B:-}" ]; then
  hdr "M7 wall_diag: dropped wall Poisson / Chebyshev plateau / near-null ($ORB N$N vs $ORBIT_B N$NB)  [ledger v11 wall_diag]"
  python3 -u wall_diag.py "$ORB" "$N" "$ORBIT_B" "${NB:?NB}" "$K"
else echo; echo "(M7 skipped: set ORBIT_B, NB for wall_diag)"; fi

if [ -z "${SKIP_DRIFT2:-}" ]; then
  hdr "M8 40 §4.3 table re-run with the new G_A (drift2_thresh.py; K_2, delta q)  [40 rows 6,7,9; ledger v12]"
  python3 -u drift2_thresh.py "$OM" "$(cat GA_new.txt)"
fi
hdr "M9 G_W, C_W (45 mode-Wiener; DECIDING: G_W vs 3.95 at K_GP=287), 40's true G_A, G_0, C_0, C_osc^W, r<=1.5 local sups (gw_cw.py)"
python3 -u gw_cw.py "$ORB" "$N" "$NP" "$K" 1.0 287 4 200 1.5 | tee gw_cw_N${N}.out
echo "  45 §5: q+dq(287) <= 1/2 iff G_W <~ 3.95; K_3(1/2) ~ 287/356/728/1050 at G_W = 2/5/11.22/20; G_W must be >= ||tau||_A (M2)"
hdr "done"
