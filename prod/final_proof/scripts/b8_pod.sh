#!/bin/bash
# b8_pod.sh -- B8 production run (146_BORDER_CERT.md Sec.5) on the pod.  Side-job limits: <= 32 cores, <= 15 GB.
#   bash scripts/b8_pod.sh [X=/workspace/gal_run/s2_k16.npz] [OUT=/workspace/gal_run/b8]
# Stages (each a separate process, each logs one JSON line per stage; exit 5 = refused by the memory model):
#   P  drop profile k=0 and k=1 (no block stored) -> documents that m-truncation (Lemma T) is NOT admissible (146 Sec.2.3)
#   A  k=0 drag border (Theorem B-rad), symbol DtN (the orbit's own closure at M < 350), float SVD off above N=2e4
#   B  k=1 phase border -> gamma enclosure (Theorem B-rad)
#   C  k=0 again with GAL_DTN=exact (146 Sec.4: the symbol closure has a near-null k=0 mode that grows with M; exact removes it)
# Every stage is wrapped in a cgroup-v1 RSS watchdog (kills the stage at 15 GB) and `timeout`.
set -u
X="${1:-/workspace/gal_run/s2_k16.npz}"; OUT="${2:-/workspace/gal_run/b8}"
HERE="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$OUT"
CAP_GB="${CAP_GB:-15}"; THREADS="${THREADS:-32}"; TMO="${TMO:-21600}"
export OPENBLAS_NUM_THREADS=$THREADS OMP_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS
K1SIZE=$(python3 - "$X" <<'EOF'
import sys, json, numpy as np
z = np.load(sys.argv[1], allow_pickle=True); m = json.loads(str(z['meta'])); s = m.get('size_spec') or m['size']
if isinstance(s, dict): s = '%s,%s,%s,%s' % (s['elems'], s['p'], s['M'], s['K'])
t = s.split(','); t[3] = '1'; print(','.join(t))       # diagonal blocks depend on the time mean only: K = 1 is exact
EOF
)
M=$(echo "$K1SIZE" | cut -d, -f3)
echo "[b8_pod] x=$X  block size $K1SIZE  M=$M  cap ${CAP_GB} GB  threads $THREADS"

desc() { local c; for c in $(pgrep -P "$1"); do echo "$c"; desc "$c"; done; }
watch() {   # $1 = pid : kill the stage if the RSS of its whole process tree > CAP_GB
  while kill -0 "$1" 2>/dev/null; do
    r=$(ps -o rss= -p "$(echo $1 $(desc $1) | tr ' ' ',')" 2>/dev/null | awk '{s+=$1} END {print s+0}')
    if [ "$r" -gt $((CAP_GB*1024*1024)) ]; then echo "[b8_pod] RSS ${r} kB > cap: kill $1"; for q in $(desc $1) $1; do kill -TERM $q 2>/dev/null; done; sleep 5; for q in $(desc $1) $1; do kill -KILL $q 2>/dev/null; done; fi
    sleep 2
  done
}
run() {     # $1 = tag, rest = b8_orbit args
  tag=$1; shift
  ( timeout "$TMO" nice -n 5 python3 -u "$HERE/b8_orbit.py" "$X" --prolong "$K1SIZE" --workers 1 --mem-cap "$CAP_GB" --store "$OUT/store_$tag" --cache "$OUT/cache" "$@" \
      --out "$OUT/$tag.json" > "$OUT/$tag.log" 2>&1 ) & pid=$!
  watch $pid & wp=$!; wait $pid; rc=$?; kill $wp 2>/dev/null
  echo "[b8_pod] stage $tag rc=$rc"; tail -3 "$OUT/$tag.log" | cut -c1-600
}
SVD=""; [ "$M" -gt 100 ] && SVD="--no-svd"
run P  --ks 0,1 --dtn symbol --profile-only
run A  --ks 0   --dtn symbol $SVD
run B  --ks 1   --dtn symbol --no-svd
run C  --ks 0   --dtn exact $SVD
echo "[b8_pod] done; results in $OUT/{P,A,B,C}.json/.log"
