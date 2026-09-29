# POD_RUNBOOK — Galerkin x̄ pipeline (run_gal.sh)

Pod: 128 cores, cgroup **v1** (`/sys/fs/cgroup/memory/`), cap 71 GB ⇒ every job ≤ 55 GB (`MEMCAP_GB=55`; the Newton
AND DNS memory pre-checks abort above it, exit 12). gal_newton's memory guard reads cgroup v1 and v2.
Re = 65 throughout (`GAL_RE`). Everything below is copy-paste; run from the directory that should hold `scripts/`.

## 0. What runs

| stage | what | size | memory | time on the pod (estimate) |
|---|---|---|---|---|
| S0 `s0_dns` | DNS from rest to the periodic orbit, projected to K=8 (`--rowb-dt`, sat_tol 1e-6, dt 5e-3, 8 workers) | 16,10, M=48 | < 1 GB | 15–40 min (≈2.8e5 steps; small sizes are dispatch-bound, workers ≤ 16) |
| S1 `s1_k8` | Newton polish, oseen PC bm=1 (`GAL_PC_MODE=oseen`), GMRES(300)+deflation 60 | 16,10,48,8 | PC 1.4 GB, RSS ≈ 2–3 GB | 10–30 min (sandbox: 7 steps, 5e-11) |
| S1 `s1_k16` | Newton polish seeded by the K=8 root | 16,10,48,16 | RSS ≈ 4 GB | 10–25 min (sandbox: 5 steps, 19 min) |
| S2 `s2_dns` | DNS re-equilibration `--init s0_dns_ck.npz`, 400 time units, dt 2.5e-3, 32 workers | 16,14, M=160 | ~2–4 GB | 15–40 min (1.6e5 steps × 3–10 ms) |
| S2 `s2_k8` | Newton polish (memory pre-check first) | 16,14,160,8 | PC 12.2 GB + Krylov 2.3 ⇒ ≈ 17 GB | 0.5–2 h (PC build ~10 min, ~5 steps × 50–250 GMRES its) |
| S2 `s2_k16` | Newton polish seeded by the K=8 root | 16,14,160,16 | PC 22.2 GB + Krylov 4.5 ⇒ ≈ 30 GB | 1–3 h (PC build 20–25 min, 4–6 steps) |
| S3 `s3_dns` (opt., `GAL_S3=1`) | production DNS on the **doc80 layout** (29 elems incl. lift, p ≤ 64), `--init` from S2, K=25, dt 7e-4, 120 workers, relax 400 units, `--verify 4,24` | doc80, M=603 | ≈ 4.6 GB | 4–6 h (≈5.7e5 steps × 30–45 ms, modelled, not measured) |
| S3 reduced (`S3_M=270 S3_DT=1.5e-3`) | same | doc80, M=270 | ≈ 2.5 GB | 1–1.5 h |

**No Newton at S3.** The factorised oseen PC is TB-scale at doc80 (M=603: 5.3e3 GB; M=270: 2.8 TB — API.md gal_pc
VERDICT). The S3 result is the DNS-projected x̄ plus its gal_core residual report (by |k| band, interior vs trace).
The residual it reports is a DNS residual (~1e-4 level at 16,10), NOT a polished 1e-10 root.

S0→S2 total ≈ 2.5–6 h; with S3 at M=603 add 4–6 h. Validated reference (sandbox, 16,10,48): St 0.14051, C_d 1.3909,
|R| 5e-11 at K=8 and K=16. S2 should move St/C_d slightly (M 48→160, p 10→14); the S1→S2 change is the result.

## 1. Get the bundle onto the pod and unpack

Sandbox: `bash scripts/gal/bundle.sh > heredoc.txt` (writes `cert/gal_bundle.b64`, ~390 KB, verifies the round trip,
prints the tar.gz sha256 prefix to stderr). Then on the pod, from the directory that should hold `scripts/`:

**A. One paste** (terminal accepts ~400 KB): paste all of `heredoc.txt`. It has this shape:

```bash
mkdir -p scripts && base64 -d > /tmp/gal_bundle.tgz <<'GAL_B64_EOF'
<contents of cert/gal_bundle.b64>
GAL_B64_EOF
[ "$(sha256sum /tmp/gal_bundle.tgz | cut -c1-16)" = <SUM> ] && tar -C scripts -xzf /tmp/gal_bundle.tgz && ls scripts/gal || echo 'BUNDLE CHECKSUM MISMATCH'
```

**B. Chunked** (if a big paste truncates): sandbox `split -l 1000 -d cert/gal_bundle.b64 /tmp/gb_` (≈76 KB each,
6 chunks), print each with `cat /tmp/gb_00` etc. On the pod FIRST run `rm -f /tmp/gal_bundle.b64`, then for each chunk in order:

```bash
cat >> /tmp/gal_bundle.b64 <<'GAL_B64_EOF'
<paste chunk>
GAL_B64_EOF
```

then `mkdir -p scripts && base64 -d /tmp/gal_bundle.b64 > /tmp/gal_bundle.tgz && sha256sum /tmp/gal_bundle.tgz | cut -c1-16`
(must equal `<SUM>`) `&& tar -C scripts -xzf /tmp/gal_bundle.tgz`.

The bundle is self-contained (verified: decoded into an empty dir, smoke PASS). Caches (`_dtncache`, `_ddcache`)
are not shipped; they are rebuilt on first use (exact DtN at M=603: ~50 s once).

## 2. Smoke test (≈ 5–10 min; do this before launching)

```bash
cd scripts/gal
python3 -c "import numpy, scipy; print(numpy.__version__, scipy.__version__)"
nproc; cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || cat /sys/fs/cgroup/memory.max   # v1 (pod) | v2
timeout 900 python3 tests/test_dns.py    2>&1 | tail -3     # ~30 s
timeout 900 python3 tests/test_newton.py 2>&1 | tail -3     # ~15–70 s
timeout 900 python3 tests/test_pc.py     2>&1 | tail -3     # ~65 s
python3 gal_pc.py memory 16,14,160,16 1 --mode oseen --cap 45 | head -1   # expect 22.186
# end-to-end driver at tiny sizes (DNS -> Newton K=2 -> K=3 -> prolong DNS -> Newton -> S3 doc80_small):
GAL_SMOKE=1 GAL_S3=1 WORK=/tmp/gal_smoke bash run_gal.sh > /tmp/gal_smoke.out 2>&1; echo exit=$?
sed -n '/run_gal SUMMARY/,$p' /tmp/gal_smoke.out
cd ../..
```

Expect `exit=0` and `status : PASS`. In smoke mode gal_checks says NO-GO (tiny sizes are unresolved; St/C_d/wall/probe
FAIL) — that is expected; only the pipeline logic is tested.

## 3. Launch (nohup, survives logout)

```bash
cd scripts/gal
WORK=$PWD/../../gal_run nohup bash run_gal.sh > ../../gal_run.out 2>&1 &
echo $! > ../../gal_run.pid; cd ../..
```

With the production DNS appended (M=603):

```bash
cd scripts/gal
GAL_S3=1 WORK=$PWD/../../gal_run nohup bash run_gal.sh > ../../gal_run.out 2>&1 &
echo $! > ../../gal_run.pid; cd ../..
```

Reduced production instead: add `S3_M=270 S3_DT=1.5e-3`. Only S3 on top of a finished S0–S2: `STAGES=3 GAL_S3=1 ...`.
Skip the S2 DNS (seed Newton from the S1 root directly): `S2_DNS=0`.

**Resume**: rerun the identical command. Finished sub-stages are skipped (`gal_run/stamps/*.done`); an interrupted DNS or
Newton continues from its checkpoint. To redo a sub-stage delete its stamp AND its npz (e.g. `rm gal_run/stamps/s2_k16.done gal_run/s2_k16.npz*`).
Stop cleanly: `kill $(cat gal_run.pid)` (the child is sent SIGTERM and checkpoints; exit 30).

## 4. Monitor

```bash
tail -n 30 gal_run/run_gal.log                                   # driver: stage starts, pre-checks, verdicts
ls gal_run/stamps/                                                # finished sub-stages
tail -n 3 gal_run/logs/s0_dns.log                                 # DNS: t, Cd, amp, St, phase, s/step, rss
grep -h '^\[Re=' gal_run/logs/s*_k*.log | tail -n 5 | cut -c1-250 # Newton status lines (|R|, k-bands, St, Cd, gmres, rss)
grep -h 'gmres ' gal_run/logs/s2_k16.log | tail -n 3              # GMRES progress inside a step
grep -h 'oseen PC' gal_run/logs/*.log                             # PC builds (time, nnz)
(cat /sys/fs/cgroup/memory/memory.usage_in_bytes 2>/dev/null || cat /sys/fs/cgroup/memory.current) | awk '{printf "%.1f GB\n",$1/2^30}'   # cgroup v1 (pod) | v2; includes page cache
top -b -n1 | head -n 15
```

## 5. Exit codes (run_gal.sh)

0 done · 1 bad setup/missing input · 10 DNS crashed · 11 DNS not saturated by t_end (rerun resumes; raise `S2_RELAX`/`S3_RELAX`/`S0_TEND`) ·
12 memory pre-check > 55 GB (Newton or DNS NOT started) · 20+r gal_newton exit r (21 maxit, 22 stall, 23 memory guard, 24 PC
unavailable, 25 continuation, 26 refused resume, 27 signal, 28 wall time) · 30 run_gal killed.
**27, 28 and 30 are resumable: rerun the identical command.** 23: lower the size or raise MEMCAP_GB (the pod cap is 71 GB).

## 5b. Threads and the DtN anchor

- Newton and gal_checks get `NEWTON_THREADS` (default min(nproc, 64)). Each DNS stage gets threads = nproc/workers, and
  an explicit `DNS_THREADS`/`S3_THREADS` is clamped so that workers×threads ≤ nproc (`NCORES` overrides nproc). The log
  line of each stage prints the effective values. If threadpoolctl is missing, the exported env vars
  (`OMP/OPENBLAS/MKL_NUM_THREADS`) take over.
- The Newton memory model is PC + 8n(GMRES_RESTART + 13 + 4·DEFL_K) + 2 GB, and the same values are passed to gal_newton.
- Before every DNS stage run_gal logs `DNS memory pre-check` = `gal_dns.dns_memory_gb('LAYOUT,M', workers)` (per-m LU +
  shared state + workers + master samples, ×1.3; ≈2× conservative vs measured PSS). Modelled: S0 0.7, S2 3.0,
  S3 M=603/120 workers 21 GB, M=270 15 GB. Check by hand: `python3 -c "import gal_dns as g; print(g.dns_memory_gb('doc80,603', 120))"`.
- The final Newton solve freezes the exact-DtN Ω-anchor and records it in `meta.dtn_anchor`. gal_checks reuses it, and
  any certificate/defect evaluation must too (`gal_bc.set_dtn_anchor(meta["dtn_anchor"])`). Check with
  `python3 -c "import json,numpy as np;print(json.loads(str(np.load('gal_run/s2_k16.npz')['meta'])).get('dtn_anchor'))"`.
  `defect_dd.load_xbar(path)` / `dd_bounds.py runtime-prod` do this automatically. (Below M=350 row B uses the DtN
  symbol; gal_newton still records an unused grid value there. The S3 DNS checkpoint also records
  `dtn_anchor`: the grid anchor of its Ω when M ≥ 350 (exact DtN), `None` in symbol mode.)

## 6. What to paste back

```bash
sed -n '/run_gal SUMMARY/,$p' gal_run/run_gal.log | tail -n 25
grep -h '^\[Re=' gal_run/logs/s*_k*.log | cut -c1-250
for f in gal_run/logs/checks_*.log; do echo "== $f"; sed -n '/GAL_CHECKS SUMMARY/,$p' $f; done
grep -hE 'fit: T=|\|R\| total|by \|k\|' gal_run/logs/s*_dns.log
grep -h 'oseen PC' gal_run/logs/*.log; echo "exit code in gal_run.out:"; tail -n 3 gal_run.out
```

If it stopped early, also: `tail -n 40 gal_run/logs/<last stage>.log`.

## 7. Applying a patch tarball to a LIVE run (v27: `cert/gal_patch_v27.tar.gz`)

Files: `gal/run_gal.sh gal/gal_dns.py gal/POD_RUNBOOK.md gal/tests/test_dns.py`. bash reads a running script
incrementally from its open file, so **never overwrite `run_gal.sh` in place** (tar/cp truncate+rewrite the same inode ->
the live driver would read new bytes at old offsets). Install by rename (new inode): the live run_gal keeps executing
its old copy (no DNS pre-check this run); later stages import the new `gal_dns.py` (additive: one new function, no
behaviour change). The new pre-check is active from the next launch/resume.

```bash
base64 -d > /tmp/gal_patch_v27.tgz <<'GAL_B64_EOF'
<contents of cert/gal_patch_v27.b64>
GAL_B64_EOF
[ "$(sha256sum /tmp/gal_patch_v27.tgz | cut -c1-16)" = <SUM> ] || echo 'PATCH CHECKSUM MISMATCH'
rm -rf /tmp/gp && mkdir /tmp/gp && tar -C /tmp/gp -xzf /tmp/gal_patch_v27.tgz && \
for f in run_gal.sh gal_dns.py POD_RUNBOOK.md tests/test_dns.py; do
  cp -p /tmp/gp/gal/$f scripts/gal/$f.new && mv -f scripts/gal/$f.new scripts/gal/$f; done && echo PATCHED
```
