#!/usr/bin/env bash
# make_bundle.sh -- build cert/side_bundle.tar.gz (v28 side jobs; SIDE_RUNBOOK.md).  Layout inside the tarball:
#   side/side_run.sh side/defect_run.py side/SIDE_RUNBOOK.md
#   side/gal/    = scripts/gal (v27 defect_dd/dd_bounds/dd_tables; caches excluded) -- a PRIVATE copy, the running
#                  Galerkin job's /workspace/scripts/gal is never touched
#   side/p29/    = side/p29/p29fix_{bessel,diag,merge}.py (v28 bessel; diag/merge = v27)
#   side/bench/  = scripts/{certinv2,certinv,pod_bench_helper}.py + pod_bench.sh
set -euo pipefail
FP=$(cd "$(dirname "$0")/.." && pwd); T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir -p "$T/side/p29" "$T/side/bench"
cp "$FP"/side/side_run.sh "$FP"/side/defect_run.py "$FP"/side/SIDE_RUNBOOK.md "$T/side/"
tar -C "$FP/scripts" --exclude='__pycache__' --exclude='*.pyc' --exclude='*.npz' --exclude='*.npy' --exclude='*.log' \
    --exclude='_ddcache' --exclude='_dtncache' --exclude='gal_run' --exclude='gal_smoke' --exclude='.pytest_cache' -cf - gal | tar -C "$T/side" -xf -
# v28: side/p29 is the SOURCE (p29fix_bessel.py has the v28 certified region test; scripts/ copy is v27)
cp "$FP"/side/p29/p29fix_bessel.py "$FP"/side/p29/p29fix_diag.py "$FP"/side/p29/p29fix_merge.py "$T/side/p29/"
cp "$FP"/scripts/certinv2.py "$FP"/scripts/certinv.py "$FP"/scripts/pod_bench_helper.py "$FP"/scripts/pod_bench.sh "$T/side/bench/"
cp /root/cyl/dnsval/pol_k16.npz "$T/side/pol_k16.npz"
chmod +x "$T/side/side_run.sh"
tar -C "$T" --sort=name --mtime='2026-01-01' --owner=0 --group=0 -czf "$FP/cert/side_bundle.tar.gz" side
SUM=$(sha256sum "$FP/cert/side_bundle.tar.gz" | cut -c1-16)
echo "$SUM" > "$FP/cert/side_bundle.sha256"
echo "wrote $FP/cert/side_bundle.tar.gz ($(wc -c < "$FP/cert/side_bundle.tar.gz") bytes, $(tar -tzf "$FP/cert/side_bundle.tar.gz" | grep -vc '/$') files) sha256[0:16] $SUM"
