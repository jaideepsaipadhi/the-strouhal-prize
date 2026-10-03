#!/usr/bin/env bash
# v67 (2026-10-01): switched GAL_BC_M0 0F -> DTN (production BC, doc 309).
# ladder300.sh (v63) -- R=200 root -> R=300 Newton ladder K = 2, 4, 8, 16 (each rung seeded by the previous root).
# Run from anywhere; rerunning resumes (converged rungs are skipped, an interrupted rung resumes its checkpoint).
# Override: SEED, W (work dir), SIZE0 (E,p,M), KS, MAXIT, PCENV.
set -u
cd "$(dirname "$0")"
export GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 GAL_THREADS=1
export GAL_PC_MODE=${GAL_PC_MODE:-oseen} GAL_PC_BM=${GAL_PC_BM:-1} GAL_PC_CAP_GB=${GAL_PC_CAP_GB:-45}
SEED=${SEED:-/workspace/R200_19_14_48_16b.npz}
W=${W:-/workspace}
SIZE0=${SIZE0:-23,14,48}
KS=${KS:-"2 4 8 16"}
MAXIT=${MAXIT:-30}
LOG=$W/ladder300.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

conv=$W/R300_${SIZE0//,/_}_2_seed.npz
if [ ! -f "$conv" ]; then
  say "convert $SEED (R=200) -> $conv (R=300, size $SIZE0,2)"
  python3 seed_domain.py "$SEED" 200 "$conv" 300 "$SIZE0,2" >> "$LOG" 2>&1 || { say "seed_domain FAILED"; exit 1; }
fi
prev=$conv
for K in $KS; do
  out=$W/R300_${SIZE0//,/_}_$K.npz
  rl=$W/R300_${SIZE0//,/_}_$K.log
  say "RUNG K=$K start: seed $prev -> $out"
  t0=$(date +%s)
  python3 gal_newton.py --seed "$prev" --size "$SIZE0,$K" --out "$out" --maxit "$MAXIT" --tol 1e-10 \
      --memcap 60 --threads 1 --gmres-restart 300 --defl-k 60 >> "$rl" 2>&1
  rc=$?
  t1=$(date +%s)
  grep -h '^\[Re=' "$rl" | tail -n 1 | cut -c1-220 >> "$LOG"
  line=$(python3 - "$out" "$rl" "$K" "$((t1-t0))" "$rc" <<'EOF'
import sys, json, re, numpy as np
out, rl, K, dt, rc = sys.argv[1:]
try:
    z = np.load(out); m = json.loads(str(z["meta"])); x = z["x"]
    its = [int(g) for g in re.findall(r"^\[Re=\S+ it\s+(\d+)\]", open(rl).read(), re.M)]
    print("RUNG K=%s iters=%d |R|=%.3e St=%.8f time=%ss rc=%s conv=%s" % (K, max(its) if its else -1,
          float(m.get("res", float("nan"))), x[-1] / np.pi, dt, rc, bool(m.get("converged_final"))))
except Exception as e:
    print("RUNG K=%s iters=? |R|=? St=? time=%ss rc=%s (no output: %s)" % (K, dt, rc, e))
EOF
)
  say "$line"
  if [ $rc -ne 0 ]; then say "rung K=$K exit $rc -- stopping (rerun this script to resume)"; exit $rc; fi
  prev=$out
done
say "ladder done"
