#!/usr/bin/env bash
# bundle.sh -- pack scripts/gal into cert/gal_bundle.b64 (tar.gz + base64), verify the decode round-trip
# (sha256 of the decoded tarball + byte-identical extraction vs the source tree), then print the paste-able pod
# heredoc that recreates ./scripts/gal on the pod.  Diagnostics go to stderr; stdout is the heredoc only.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"           # .../final_proof/scripts/gal
ROOT="$(cd "$HERE/../.." && pwd)"                               # .../final_proof
OUT="$ROOT/cert/gal_bundle.b64"
mkdir -p "$ROOT/cert"
EXC=(--exclude='__pycache__' --exclude='*.pyc' --exclude='*.npz' --exclude='*.npy' --exclude='*.log' --exclude='gal_run' --exclude='gal_smoke' --exclude='_dtncache' --exclude='_ddcache' --exclude='.pytest_cache' --exclude='stamps')
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
tar -C "$ROOT/scripts" "${EXC[@]}" --sort=name --mtime='2026-01-01' --owner=0 --group=0 -czf "$TMP/b.tgz" gal
base64 -w 76 "$TMP/b.tgz" > "$OUT"
SUM=$(sha256sum "$TMP/b.tgz" | cut -c1-16)
# round-trip: decode the .b64 exactly as the pod will, compare hash, extract, diff against source
base64 -d "$OUT" > "$TMP/rt.tgz"
[ "$(sha256sum "$TMP/rt.tgz" | cut -c1-16)" = "$SUM" ] || { echo "bundle.sh: DECODE ROUND-TRIP HASH MISMATCH" >&2; exit 1; }
mkdir "$TMP/x"; tar -C "$TMP/x" -xzf "$TMP/rt.tgz"
diff -r "${EXC[@]/--exclude=/-x}" "$HERE" "$TMP/x/gal" >&2 || { echo "bundle.sh: EXTRACTED TREE DIFFERS FROM SOURCE" >&2; exit 1; }
NF=$(tar -tzf "$TMP/rt.tgz" | grep -vc '/$')
echo "# wrote $OUT ($(wc -c <"$OUT") bytes b64, $NF files, tar.gz sha256 $SUM); round-trip OK" >&2
echo "# ---- paste on the pod (creates ./scripts/gal, then run: bash scripts/gal/run_gal.sh) ----"
echo "mkdir -p scripts && base64 -d > /tmp/gal_bundle.tgz <<'GAL_B64_EOF'"
cat "$OUT"
echo "GAL_B64_EOF"
echo "[ \"\$(sha256sum /tmp/gal_bundle.tgz | cut -c1-16)\" = $SUM ] && tar -C scripts -xzf /tmp/gal_bundle.tgz && ls scripts/gal || echo 'BUNDLE CHECKSUM MISMATCH (expect $SUM)'"
