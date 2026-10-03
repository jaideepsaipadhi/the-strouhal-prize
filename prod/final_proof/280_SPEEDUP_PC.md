# 280 — Oseen PC speed-up: parallel build/apply, factor cache, matvec memo (v61)

Scope: `scripts/gal/gal_pc.py` (original kept as `gal_pc.py.bak_v61`), new helper `scripts/gal/gal_pc_par.py`,
new test/bench `scripts/gal/tests/test_pc_speed.py`. **Every change is behind an env flag, default OFF**; with no
flag set, `OseenPC` runs the same operations in the same order (the per-k body moved verbatim into
`OseenPC._build_k`) — verified bitwise identical to the `.bak_v61` code path (`tests/test_pc.py::test_oseen`
passes unchanged; see Tests).

## 1. Flags

| flag | default | effect |
|---|---|---|
| `GAL_PC_PROCS=N` | off (1) | N forked workers build the K+1 per-harmonic blocks **and keep them**; every `P.apply` scatters R_k to the owners and gathers y_k (persistent pool — SuperLU does not pickle). |
| `GAL_PC_PROCS_THREADS=t` | 0 = inherit | BLAS threads per worker. Inherit ⇒ bitwise equal to OFF. Any other value changes dense-BLAS rounding (measured 1.7e-12 rel for 1 vs 2 threads — the same thing as changing `GAL_THREADS`). |
| `GAL_PC_PROCS_OVH_GB` | 1.0 | per-worker private-memory allowance in the guard |
| `GAL_PC_PROCS_MEMCAP_GB` | cgroup limit (v1 or v2), else MemTotal | guard budget |
| `GAL_PC_CACHE=dir` | off | per-harmonic disk cache, `dir/<size>_<key24>/k###.<mode>.npz` + `meta.json` |
| `GAL_PC_CACHE_MODE` | `matrix` | `matrix`: store equilibrated B_k, dr, dc, Woodbury (Z, Vc, cf); a hit re-runs only `splu(B_k)` ⇒ **bitwise** the fresh PC. `factors`: store L, U, perm_r, perm_c; a hit skips gstrf (triangles re-wrapped by SuperLU without pivoting) but differs from a fresh build by rounding: 2.6e-14 at 8,8,24,3, **1.6e-12 at 19,14,48,1** (over the 1e-12 bar ⇒ not the default) |
| `GAL_PC_CACHE_KEEP` | 3 | entries (states) kept per size, newest by mtime; older ones deleted |
| `GAL_FAST_EVAL=1` | off | memoises `RadialBasis.eval(r, d)` and `Core.test_fields(r)` (pure functions of the quadrature chunk) — matvec fix, item 3. Byte cap `GAL_FAST_EVAL_GB` (default 2; needs ≈0.46 GB at 19,14,48,16) |

The flags compose (PROCS+CACHE: each worker loads or builds+saves its own harmonics).

## 2. Design

**Parallel build + apply (`GAL_PC_PROCS`).** The K+1 harmonics are independent (harmonic couplings are dropped in
the Oseen PC). `gal_pc_par.OseenPool` forks N workers (`multiprocessing` fork context) *after* the parent has set up
the Core and warmed the `_probe_R` memo (installed by `gal_pc._ProbeMemo`, so the workers inherit it rather than
each recomputing it). Harmonics are dealt round-robin. Each worker runs `OseenPC._build_k` (same code as the
sequential path), keeps `{k: (SuperLU, dr, dc, Woodbury)}` in its own memory and reports `(nnz, rank, time, USS)`.
Then it serves solve requests: `P._field` sends each worker the list of its `(k, R_k)` — **all sends before any
receive**, so the per-k solves (SuperLU + Woodbury) run concurrently — and reassembles. SuperLU holds the GIL
(checked: 2 threads = no speed-up for `solve` or `splu`), so threads cannot do this; processes are required.
`refresh(x)` first shuts the old pool (`OseenPC.close()`), so memory does not double. Workers are daemons; a
worker death (OOM kill) raises `RuntimeError` in the parent (no silent fallback). gal_newton's MemGuard reads the
cgroup working set, so worker memory is counted there too.

**Memory guard.** P = largest ≤ min(N, K+1) with
`parent RSS + lu + woodbury + work + P·(assembly + lu/(K+1) + OVH) ≤ 0.85·limit` (model terms from
`pc_memory_gb(..., detail=True)`). If P < N it is printed as a NOTE (P changes speed only, never the PC). At
19,14,48,16: lu 6.66 GB, wood 0.60, assembly 0.37, lu/k 0.39 ⇒ per worker 1.76 GB with OVH 1; with a 66 GB cap and
a ~5 GB parent, P = 17 fits (base ≈ 12.4 GB + 17·1.76 = 42 GB < 56 GB). Measured worker USS at pod per-k
dimensions (19,14,48,1, GAL_R=200): **0.79 GB** (its LU + Woodbury + transients), so OVH=1 is conservative.

**Cache (`GAL_PC_CACHE`).** Key = sha256 over: size, K/M/n, `gal_core.RE`, `gal_core.RDOM` (GAL_R), lift flag,
bm/dtype/LU order, `use_bc_rows`, Ω of x (%.12g), `Core.Omega_current` (%.12g), the frozen DtN anchor and the
grid DtN anchor of Ω (%.12g), **sha256 of the full state x** (bytes), every `GAL_*` env var except run-control
ones (`_ENV_IGNORE` in gal_pc_par.py: PROCS/CACHE/threads/caps/defl/dns/cache paths), sha256 of the sources
`gal_jac gal_core gal_bc gal_basis gal_fourier gal_pc gal_bc_k1patch gal_dtn_k1 gal_jac_standin`, and the
scipy/numpy versions. Writes are atomic (tmp + rename); an unreadable entry is rebuilt with a log line.

*What invalidates it (= a different key, i.e. a miss, never a stale hit):* any change of the state x (every Newton
step, so the cache only helps a **restart from the same checkpoint** or a re-run of the same seed), of size, Re,
GAL_R, lift, DtN anchor/Ω, bm/dtype, any physics `GAL_*` variable, any edit of the listed source files, or a
scipy/numpy upgrade. *Not* keyed (by design, they do not change the matrices): PROCS/threads/memory caps, the
phase reference (only enters the bordering, which is recomputed every build). Not detected: edits to modules
outside the list (e.g. `tl_common.py`, `vendor/`) or changes to data files read at import (e.g. `_dtncache`
contents) — clear the cache after changing those. Size on disk (matrix mode): ≈ 68 MB/harmonic at 19,14,48,1
⇒ ≈ 1.2 GB per state at 19,14,48,16 (factors mode ≈ 5.7 GB).

## 3. Profile (cProfile, local, 2 CPUs, OPENBLAS_NUM_THREADS=1)

**PC build, pod per-k dimensions** (`19,14,48,1`, GAL_R=200: n=229, N_k=22213, LU nnz/k 1.75e7 vs pod 1.51e7),
total 40 s for 2 harmonics ⇒ **≈20 s per harmonic**:

| where | s (2 harmonics) |
|---|---|
| `gal_jac.block` own Python/numpy (dense n×n band assembly, complex elementwise on (nm, nq_chunk, n)) | 16.0 |
| `einsum` bmm inside `block` | 10.7 |
| SuperLU `gstrf` (the factorisation itself) | 4.7 |
| SuperLU `solve` (Woodbury Z: 98 RHS per k) | 3.7 |
| `test_fields`, basis eval, SVD, misc. | ~4 |

So locally the build is ~75 % **assembly**, ~12 % factorisation. Local per-k (≈20 s) is ~6× faster than the pod's
36 min/17 ≈ 127 s per k; I cannot explain that gap from here (candidate: BLAS oversubscription with a large
`GAL_THREADS` on 128 cores — locally 2 BLAS threads made the small-size build 3–5× *slower* than 1 thread at
8,8,24,3, though not at 19,14,48,1). The bench commands below include a 1-thread OFF run that tests this directly.

**PC apply** (19,14,48,1): 125 ms for 2 harmonics, ≈92 % SuperLU `solve`, rest Woodbury/packing ⇒ ≈1 s per apply
at K=16 sequentially. Not the 15 s/iteration.

**Jacobian matvec** (`gal_jac.jac_action`, 10,14,48,3): 0.78 s, of which basis evaluation re-done every call
(`RadialBasis.eval` → `polyval`/`polyder`/`_bubble`/`_dP`) and `Core.test_fields` (both functions of the
quadrature chunk only) are **~60 %**; `tensordot` in `Core.fields` ~8 %, FFTs (pocketfft c2r/r2c) ~9 %. The
FFTs and tensordots are not the problem; the Python-level basis re-evaluation is. **Fix implemented**
(`GAL_FAST_EVAL=1`): memoise both per chunk (read-only arrays, byte-capped). Measured, bitwise identical:

| size | matvec OFF | matvec FAST_EVAL |
|---|---|---|
| 10,14,48,3 | 0.78 s | 0.25 s |
| 19,14,48,4 (GAL_R=200) | 1.78 s | 0.57 s |
| 19,14,48,8 (GAL_R=200) | 2.18 s | 1.03 s |
| 19,14,48,16 (extrapolated, +0.1 s/K) | ≈3.0 s | ≈1.95 s |

It also shortens the PC assembly (`block` calls the same evaluators): 18.0 → 14.5 s at 10,14,48,3.
Remaining K-dependent matvec cost is the `_lin_momentum` products/FFTs (∝ K). A further fix, not done
(it is in gal_jac, outside this task's scope): `gal_jac.block` builds dense (nm, n, n) blocks with Python-level
complex elementwise ops per (chunk, d); vectorising over d and using real/imag-split `matmul` instead of
`einsum` on complex arrays would attack the 75 % assembly share.

Even with all of this, local numbers put a K=16 GMRES iteration at ≈3 s (matvec) + ≈1 s (PC) + orthogonalisation,
not 15 s — the pod's 15 s is consistent with the same ~5× pod slowdown as the build; the 1-thread bench run
will show whether it is thread oversubscription.

## 4. Tests (local, 2 CPUs)

`python3 tests/test_pc_speed.py local` (8,8,24,3 wake state, 3 random vectors, PC action compared to OFF):

```
  OFF                    build   2.24s
  PROCS=2                build   2.47s      max rel diff vs OFF 0.00e+00  bitwise=True
  CACHE miss             build   2.13s      max rel diff vs OFF 0.00e+00  bitwise=True
  CACHE hit              build   0.27s      max rel diff vs OFF 0.00e+00  bitwise=True
  PROCS=2+CACHE hit      build   0.89s      max rel diff vs OFF 0.00e+00  bitwise=True
  FAST_EVAL matvec max rel diff 0.00e+00 bitwise=True
OK (worst PC diff 0.00e+00)
```

Also: 6,8,16,2 same result (bitwise); refresh with a live pool shuts the old workers and matches OFF bitwise;
right-preconditioned GMRES with the pooled PC on 8,8,24,3 converges (39 its, rel 6e-9);
`tests/test_pc.py::test_oseen` + `test_oseen_memory` pass (flags OFF); `bench`/`compare` checked on a synthetic
seed (bitwise PC action and matvec, PROCS=2 + FAST_EVAL vs OFF).

Timings (OPENBLAS_NUM_THREADS=1; this box is noisy, ±30 % run to run; 2 CPUs so N=2 is the ceiling):

| size | OFF build | PROCS=2 build | OFF apply | PROCS=2 apply | cache hit (matrix) |
|---|---|---|---|---|---|
| 10,14,48,5 | 7.7 s | 4.85 s | 40 ms | 25 ms | — |
| 19,14,48,1, GAL_R=200 (pod per-k dims) | 43.8 s | 24.5 s (per-k max 19.0 s) | 129 ms | 75 ms | 6.2 s vs 43.7 s miss, bitwise |

At tiny sizes (8,8,24,3) the pool is *not* faster (fork + IPC + 2-core contention); it only pays once a
harmonic takes seconds.

**Pod estimate (19,14,48,16, 128 cores):** build wall ≈ max per-k time + serial parent part (probe memo, border,
one `_field`). If the pod per-k stays ≈127 s: `GAL_PC_PROCS=17` ⇒ ≈2.5–3.5 min instead of 36 min (≈10–14×).
If the 1-thread run shows the 6× gap is thread oversubscription, per-k drops towards ~20 s and the pooled build
towards ~0.5–1 min. Cache hit (matrix mode) ≈ gstrf + load ≈ 15 % of per-k locally ⇒ ≈5–6 min sequential, well under
1 min with PROCS=17. PC apply with the pool ≈ one harmonic's solve instead of 17 (≈1/10 of the sequential apply,
IPC ≈ 17×0.36 MB per apply). Memory: pool ≈ 42 GB modelled upper bound, measured per-worker USS suggests ≈ 25 GB.
These are estimates, not pod measurements.

## 5. Pod: deploy

Either the full bundle (POD_RUNBOOK §1: `bash scripts/gal/bundle.sh > heredoc.txt`, paste; it now contains the
three new/changed files), or only the v61 files. Sandbox:

```bash
cd /root/cyl/prod/final_proof/scripts
tar --owner=0 --group=0 -czf /tmp/v61.tgz gal/gal_pc.py gal/gal_pc.py.bak_v61 gal/gal_pc_par.py gal/tests/test_pc_speed.py
sha256sum /tmp/v61.tgz | cut -c1-16; base64 -w76 /tmp/v61.tgz > /tmp/v61.b64; wc -c /tmp/v61.b64   # ~44 KB
```

Pod, from the directory that holds `scripts/`:

```bash
base64 -d > /tmp/v61.tgz <<'V61_EOF'
<paste /tmp/v61.b64>
V61_EOF
[ "$(sha256sum /tmp/v61.tgz | cut -c1-16)" = <SUM> ] && tar -C scripts -xzf /tmp/v61.tgz && echo DEPLOYED
cd scripts/gal && python3 tests/test_pc_speed.py local        # ~1 min: must print OK, all bitwise=True
```

Nothing changes for running jobs until a flag is exported (run_gal.sh does not set them).

## 6. Pod: timed comparison (PC build only; 19,14,48,16, GAL_R=200, seed /workspace/R200_19_14_48_16b.npz)

`bench` = one oseen PC build (bm=1, f64) with the current env, then 3 applies and 2 matvecs on a fixed vector;
it prints `BENCH ... build Xs` and saves the PC action for `compare`. Re is taken from the checkpoint meta unless
`GAL_RE` is exported; the DtN anchor from meta `dtn_anchor` (else frozen at the grid anchor of Ω) — the same
for every run, so the runs are comparable. Run them one after another (not concurrently).

```bash
cd scripts/gal
export GAL_R=200 GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_MEMCAP_GB=60
S=/workspace/R200_19_14_48_16b.npz; B="python3 tests/test_pc_speed.py"; L=/workspace/pc_bench; mkdir -p $L

# (a) baseline, flags OFF, your usual threads
$B bench 19,14,48,16 $S $L/off.npz 2>&1 | tee $L/off.log
# (b) pool: 17 workers (one harmonic each), BLAS threads inherited  => expect bitwise == (a)
GAL_PC_PROCS=17 $B bench 19,14,48,16 $S $L/p17.npz 2>&1 | tee $L/p17.log
# (c) pool + matvec/assembly memo                                     => expect bitwise == (a)
GAL_PC_PROCS=17 GAL_FAST_EVAL=1 $B bench 19,14,48,16 $S $L/p17f.npz 2>&1 | tee $L/p17f.log
# (d) cache: first run = miss (builds + saves ~1.2 GB), second = hit    => both bitwise == (a)
GAL_PC_PROCS=17 GAL_PC_CACHE=/workspace/pccache $B bench 19,14,48,16 $S $L/c1.npz 2>&1 | tee $L/c1.log
GAL_PC_PROCS=17 GAL_PC_CACHE=/workspace/pccache $B bench 19,14,48,16 $S $L/c2.npz 2>&1 | tee $L/c2.log
# (e) diagnostic for the ~6x pod-vs-sandbox per-core gap: flags OFF, ONE BLAS thread
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 GAL_THREADS=1 $B bench 19,14,48,16 $S $L/off1.npz 2>&1 | tee $L/off1.log

for r in p17 p17f c1 c2 off1; do echo "== off vs $r"; $B compare $L/off.npz $L/$r.npz; done
grep -h "BENCH\|gal_pc_par\] \(guard\|pool\|NOTE\|cache\)" $L/*.log
```

Expected: `compare` prints `y: ... bitwise=True` for p17, p17f, c1, c2 (for off1 a ~1e-12-level difference is
expected — BLAS thread count changes rounding in the dense SVD/Woodbury steps, exactly as changing GAL_THREADS
does). The `pool` log line gives the per-k max build time and worker USS; the guard line shows the memory
arithmetic. If (e) is much faster than (a), set `GAL_THREADS` small for the Newton job (or
`GAL_PC_PROCS_THREADS=1` for the workers) — that is a separate decision (not bitwise vs the current runs).

To use in production: export `GAL_PC_PROCS=17 GAL_FAST_EVAL=1` (and `GAL_PC_CACHE=/workspace/pccache` if restarts
from the same checkpoint are expected) before `run_gal.sh` / `gal_newton.py`. To revert: unset them, or
`cp gal_pc.py.bak_v61 gal_pc.py`.

## 7. Caveats (honest)

- No pod measurement exists yet; all pod numbers above are extrapolations from a 2-CPU sandbox, where per-k
  cost at the pod's per-k dimensions is ≈20 s, not ≈127 s. Run (a)–(e) before relying on the estimates.
- The cache only hits for the identical state x (restart from a checkpoint); each Newton refresh is a miss and
  writes ~1.2 GB (kept: newest 3 per size).
- `GAL_PC_PROCS` fork-copies the parent; if the parent holds a large GMRES basis when `refresh` is called, the
  pages are shared copy-on-write (not duplicated) unless written — the guard nevertheless charges parent RSS
  once plus 1 GB per worker.
- `P.fac` is `None` in pool mode (factors live in the workers); `P._solve_k` is therefore only usable with the
  pool off (only tests/test_pc.py uses it, with flags off).

## 8. Unified diffs

### gal_pc.py (vs gal_pc.py.bak_v61)

```diff
--- gal_pc.py.bak_v61	2026-09-30 20:51:58.471330426 +0000
+++ gal_pc.py	2026-09-30 21:09:04.325011433 +0000
@@ -59,6 +59,10 @@
     import gal_jac_standin as J
     STANDIN = True
 
+if os.environ.get("GAL_FAST_EVAL", "") == "1" and not STANDIN:    # v61, default OFF: memoised basis/test fields
+    import gal_pc_par as _gpp
+    _gpp.install_fast_eval()
+
 
 class GalPCMemoryError(MemoryError):
     """Raised by make_pc BEFORE any assembly when the modelled PC memory exceeds the cap."""
@@ -497,38 +501,21 @@
         nm = 2 * M + 1
         ti = np.asarray(C.basis.trace_idx)
         cdt = np.complex64 if self.dtype == "f32" else np.complex128
+        self.close()                         # v61: shut down a previous worker pool (GAL_PC_PROCS) first
         self.fac, nnz, rank = [], 0, []
+        procs = int(os.environ.get("GAL_PC_PROCS", "") or 1)      # v61 flags, default OFF: 280_SPEEDUP_PC.md
+        cache = os.environ.get("GAL_PC_CACHE", "")
         with _ProbeMemo():
-            for k in range(K + 1):
-                B = J.block(C, c, Om, k, k, self.bm).tocsr()
-                lr = None
-                if C.use_bc_rows:
-                    kept, band, lr = _closure_parts(C, Om, k, self.bm)
-                    r_, c_, v_ = [], [], []
-                    for key in set(kept) | set(band):
-                        D = kept.get(key, 0) - band.get(key, 0)
-                        if np.any(D):
-                            tt, jj = np.nonzero(D)
-                            r_.append(key[0] * n + ti[tt]); c_.append(key[1] * n + jj); v_.append(D[tt, jj])
-                    if r_:
-                        B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
-                                              shape=B.shape)
-                dr = 1.0 / np.maximum(abs(B).max(axis=1).toarray().ravel(), 1e-300)
-                B = sp.diags(dr) @ B
-                dc = 1.0 / np.maximum(abs(B).max(axis=0).toarray().ravel(), 1e-300)
-                B = (B @ sp.diags(dc)).tocsc().astype(cdt)
-                lu = spla.splu(B, permc_spec=self.order, diag_pivot_thresh=1.0 if self.order == "NATURAL" else 0.1,
-                               options=dict(SymmetricMode=False))
-                del B
-                nnz += lu.L.nnz + lu.U.nnz
-                f = dict(lu=lu, dr=dr, dc=dc, wood=None)
-                self.fac.append(f)
-                if lr is not None:
-                    rows, U, Vc = lr
-                    rank.append(U.shape[1])
-                    PU = np.zeros((nm * n, U.shape[1]), complex); PU[rows] = U
-                    Z = self._sb(f, PU)
-                    f["wood"] = (Z, Vc, sla.lu_factor(np.eye(U.shape[1]) + Vc @ Z))
+            if procs > 1 or cache:
+                import gal_pc_par
+                nnz, rank = gal_pc_par.build_oseen(self, C, c, Om, x, procs, cache, cdt)
+            else:
+                for k in range(K + 1):
+                    f, nk, rk = self._build_k(C, c, Om, k, cdt)
+                    nnz += nk
+                    self.fac.append(f)
+                    if rk is not None:
+                        rank.append(rk)
         u, phi = J.border(x, self.size)
         self.phi = phi
         self.z = self._field(u)
@@ -546,6 +533,57 @@
                   f"build {self.report['t_total']:.0f}s", flush=True)
         return self
 
+    def _build_k(self, C, c, Om, k, cdt, want_B=False):
+        """Harmonic k: assemble, equilibrate, factor, Woodbury -> (f, nnz_k, woodbury rank or None).
+        v61: body moved verbatim out of refresh (same operations, same order) so the sequential, the pooled
+        (GAL_PC_PROCS) and the cached (GAL_PC_CACHE) paths share one code path."""
+        n, nm = C.n, 2 * C.M + 1
+        ti = np.asarray(C.basis.trace_idx)
+        B = J.block(C, c, Om, k, k, self.bm).tocsr()
+        lr = None
+        if C.use_bc_rows:
+            kept, band, lr = _closure_parts(C, Om, k, self.bm)
+            r_, c_, v_ = [], [], []
+            for key in set(kept) | set(band):
+                D = kept.get(key, 0) - band.get(key, 0)
+                if np.any(D):
+                    tt, jj = np.nonzero(D)
+                    r_.append(key[0] * n + ti[tt]); c_.append(key[1] * n + jj); v_.append(D[tt, jj])
+            if r_:
+                B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))),
+                                      shape=B.shape)
+        dr = 1.0 / np.maximum(abs(B).max(axis=1).toarray().ravel(), 1e-300)
+        B = sp.diags(dr) @ B
+        dc = 1.0 / np.maximum(abs(B).max(axis=0).toarray().ravel(), 1e-300)
+        B = (B @ sp.diags(dc)).tocsc().astype(cdt)
+        lu = self._factor(B)
+        if want_B:
+            keep = B
+        del B
+        nnz_k = lu.L.nnz + lu.U.nnz
+        f = dict(lu=lu, dr=dr, dc=dc, wood=None)
+        if want_B:
+            f["B"] = keep
+        rk = None
+        if lr is not None:
+            rows, U, Vc = lr
+            rk = U.shape[1]
+            PU = np.zeros((nm * n, U.shape[1]), complex); PU[rows] = U
+            Z = self._sb(f, PU)
+            f["wood"] = (Z, Vc, sla.lu_factor(np.eye(U.shape[1]) + Vc @ Z))
+        return f, nnz_k, rk
+
+    def _factor(self, B):
+        return spla.splu(B, permc_spec=self.order, diag_pivot_thresh=1.0 if self.order == "NATURAL" else 0.1,
+                         options=dict(SymmetricMode=False))
+
+    def close(self):
+        """v61: stop the GAL_PC_PROCS worker pool (no-op otherwise)."""
+        pool = getattr(self, "pool", None)
+        self.pool = None
+        if pool is not None:
+            pool.close()
+
     @staticmethod
     def _sb(f, b):
         lu = f["lu"]
@@ -567,8 +605,13 @@
         K, M, n = C.K, C.M, C.n
         R = gf.unpack(np.asarray(fv, float).reshape(-1, n), K, M, -1)
         out = np.zeros_like(R)
-        for k in range(K + 1):
-            out[K + k] = self._solve_k(k, R[K + k].ravel()).reshape(2 * M + 1, n)
+        if getattr(self, "pool", None) is not None:            # v61 GAL_PC_PROCS: solves run in the workers
+            ys = self.pool.solve({k: R[K + k].ravel() for k in range(K + 1)})
+            for k in range(K + 1):
+                out[K + k] = ys[k].reshape(2 * M + 1, n)
+        else:
+            for k in range(K + 1):
+                out[K + k] = self._solve_k(k, R[K + k].ravel()).reshape(2 * M + 1, n)
         out[:K] = np.conj(out[K + 1:][::-1, ::-1])
         out = gf.P_S(gf.make_real(out), -1)
         return gf.pack(out, -1).real.ravel()
```

### gal_pc_par.py (new file)

```diff
--- /dev/null
+++ scripts/gal/gal_pc_par.py
@@ -0,0 +1,478 @@
+"""gal_pc_par.py -- v61 speed-ups for gal_pc.OseenPC (mode 'oseen').  Everything here is OFF by default and
+reached only through env flags read in gal_pc.OseenPC.refresh:
+
+  GAL_PC_PROCS=N   N > 1: the K+1 per-harmonic factorisations are built by N forked worker processes, and each
+                   worker KEEPS its SuperLU objects (they do not pickle) and serves the block solves of every
+                   later P.apply (a persistent pool; the parent only scatters R_k / gathers y_k).  Same code
+                   (OseenPC._build_k / _solve_k) in the same process-local order => bitwise the same factors
+                   and the same PC action as the sequential path.  N is lowered (announced, never silently) by a
+                   memory guard: see proc_guard.
+  GAL_PC_CACHE=dir cache every harmonic on disk under dir/<size>_<key>/k###.<mode>.npz, key = cache_key(...)
+                   (size, Re, GAL_R, lift, Omega and DtN anchor, sha256 of the state x, bm/dtype/order, physics
+                   GAL_* env, sha256 of the gal_* sources, scipy/numpy versions).
+  GAL_PC_CACHE_MODE=matrix (default): store the assembled, equilibrated block B_k + dr, dc + Woodbury (Z, Vc, cf);
+                   a hit skips assembly/closure/SVD/Woodbury and re-runs only splu(B_k) -> BITWISE the fresh PC.
+                   =factors: store L, U, perm_r, perm_c instead; a hit re-'factors' the triangles (~O(nnz),
+                   _TriLU) -> no gstrf at all, but the PC action differs from a fresh build by rounding
+                   (measured 2.6e-14 rel at 8,8,24,3 but 1.6e-12 at 19,14,48,1 -- above a 1e-12 tolerance).
+  GAL_PC_PROCS_THREADS  BLAS threads per worker (default 0 = inherit the parent's).  Inherit => the pooled PC is
+                   BITWISE the sequential one; any other count changes dense-BLAS rounding in the SVD/Woodbury
+                   (measured 1.7e-12 rel at 8,8,24,3 for 1 vs 2 threads -- the same effect as changing GAL_THREADS).
+  GAL_PC_CACHE_KEEP     entries (states) kept per size, newest by mtime (default 3; ~5.7 GB each at 19,14,48,16)
+  GAL_PC_PROCS_OVH_GB   per-worker private-memory allowance used by the guard (default 1.0)
+  GAL_PC_PROCS_MEMCAP_GB  memory budget for the guard (default: cgroup memory.max, else MemTotal)
+
+Both flags compose: with PROCS and CACHE, each worker loads (hit) or builds+saves (miss) its own harmonics.
+"""
+import os
+import sys
+import time
+import json
+import hashlib
+import traceback
+import numpy as np
+import scipy
+import scipy.sparse as sp
+import scipy.sparse.linalg as spla
+
+HERE = os.path.dirname(os.path.abspath(__file__))
+_SRC = ("gal_jac.py", "gal_core.py", "gal_bc.py", "gal_basis.py", "gal_fourier.py", "gal_pc.py",
+        "gal_bc_k1patch.py", "gal_dtn_k1.py", "gal_jac_standin.py")
+# GAL_* variables that do NOT change the PC matrices (run control, paths, threads); every other GAL_* is keyed.
+_ENV_IGNORE = {"GAL_PC_PROCS", "GAL_PC_CACHE", "GAL_PC_PROCS_OVH_GB", "GAL_PC_PROCS_MEMCAP_GB", "GAL_PC_MEMCAP_GB",
+               "GAL_PC_CAP_GB", "GAL_THREADS", "GAL_SMOKE", "GAL_CHECKS", "GAL_DEFL_LOAD", "GAL_DEFL_SAVE",
+               "GAL_DEFL_STALE_Y", "GAL_DNS_CMD_TIMEOUT", "GAL_DNS_MEMDEBUG", "GAL_DNS_BARRIER_TIMEOUT",
+               "GAL_DD_CACHE", "GAL_HOPF_CACHE", "GAL_DTN_CACHE", "GAL_FAST_EVAL", "GAL_FAST_EVAL_GB", "GAL_PC",
+               "GAL_PC_CACHE_MODE", "GAL_PC_CACHE_KEEP", "GAL_PC_PROCS_THREADS"}
+
+
+def _log(msg):
+    print(f"[gal_pc_par] {msg}", flush=True)
+
+
+# ============================================================================ cache
+def cache_key(pc, C, x, Om):
+    """sha256 over everything the per-k matrices depend on.  See 280_SPEEDUP_PC.md 'what invalidates'."""
+    import gal_core as gc
+    h = hashlib.sha256()
+    try:
+        import gal_bc as bc
+        anc = bc.get_dtn_anchor()
+        grid = bc.dtn_anchor(Om)
+    except Exception:                                   # noqa: BLE001 (stand-in / no gal_bc)
+        anc = grid = None
+    omc = getattr(C, "Omega_current", None)
+    r12 = lambda v: None if v is None else "%.12g" % float(v)  # noqa: E731
+    meta = dict(size=pc.size, Re=getattr(gc, "RE", None), R=getattr(gc, "RDOM", None),
+                lift=(gc._env_lift() if hasattr(gc, "_env_lift") else None),
+                K=C.K, M=C.M, n=C.n, bm=pc.bm, dtype=pc.dtype, order=pc.order,
+                Omega=r12(Om), Omega_current=r12(omc), dtn_anchor_frozen=r12(anc), dtn_anchor_grid=r12(grid),
+                use_bc_rows=bool(getattr(C, "use_bc_rows", False)),
+                env={k: v for k, v in sorted(os.environ.items()) if k.startswith("GAL_") and k not in _ENV_IGNORE},
+                scipy=scipy.__version__, numpy=np.__version__)
+    h.update(json.dumps(meta, sort_keys=True, default=str).encode())
+    h.update(np.ascontiguousarray(np.asarray(x, float)).tobytes())
+    for f in _SRC:
+        p = os.path.join(HERE, f)
+        if os.path.exists(p):
+            with open(p, "rb") as fh:
+                h.update(f.encode() + fh.read())
+    return h.hexdigest()[:24], meta
+
+
+class _TriLU:
+    """Solve with cached factors:  Pr A Pc = L U  (scipy convention), A^-1 b = Pc U^-1 L^-1 Pr b.
+    L and U are re-'factored' by SuperLU in NATURAL order without pivoting (diag_pivot_thresh=0): a
+    triangular matrix is its own factor, so this is ~O(nnz) and reproduces L, U exactly (checked on load)."""
+
+    class _Stub:
+        def __init__(self, dtype, nnz):
+            self.dtype, self.nnz = dtype, nnz
+
+    def __init__(self, L, U, perm_r, perm_c):
+        o = dict(SymmetricMode=False, Equil=False)
+        self.n = L.shape[0]
+        self.lL = spla.splu(L, permc_spec="NATURAL", diag_pivot_thresh=0.0, options=o)
+        self.lU = spla.splu(U, permc_spec="NATURAL", diag_pivot_thresh=0.0, options=o)
+        ident = np.arange(self.n)
+        if not (np.array_equal(self.lL.perm_r, ident) and np.array_equal(self.lU.perm_r, ident)
+                and self.lL.L.nnz == L.nnz and self.lU.U.nnz == U.nnz):
+            raise RuntimeError("gal_pc_par: triangular re-factorisation of cached L/U pivoted or filled")
+        self.perm_r, self.perm_c = np.asarray(perm_r), np.asarray(perm_c)
+        self.pc_ident = bool(np.array_equal(self.perm_c, ident))
+        self.L = self._Stub(L.dtype, L.nnz)
+        self.U = self._Stub(U.dtype, U.nnz)
+
+    def solve(self, b):
+        y = np.empty_like(b)
+        y[self.perm_r] = b
+        z = self.lU.solve(self.lL.solve(y))
+        return z if self.pc_ident else z[self.perm_c]
+
+
+def _mode():
+    m = os.environ.get("GAL_PC_CACHE_MODE", "matrix")
+    if m not in ("matrix", "factors"):
+        raise ValueError(f"GAL_PC_CACHE_MODE={m!r}: 'matrix' | 'factors'")
+    return m
+
+
+def _save_k(path, f, nnz_k, rk, mode):
+    d = dict(nnz=nnz_k, rk=-1 if rk is None else rk, dr=f["dr"], dc=f["dc"], mode=mode)
+    if mode == "matrix":                         # the equilibrated block itself: refactored bitwise on a hit
+        B = f["B"]
+        d.update(n=B.shape[0], B_data=B.data, B_ind=B.indices, B_ptr=B.indptr)
+    else:
+        lu = f["lu"]
+        L, U = lu.L.tocsc(), lu.U.tocsc()
+        d.update(n=L.shape[0], L_data=L.data, L_ind=L.indices, L_ptr=L.indptr, U_data=U.data, U_ind=U.indices,
+                 U_ptr=U.indptr, perm_r=lu.perm_r, perm_c=lu.perm_c)
+    if f["wood"] is not None:
+        Z, Vc, (lf, piv) = f["wood"]
+        d.update(Z=Z, V_data=Vc.data, V_ind=Vc.indices, V_ptr=Vc.indptr, V_shape=np.array(Vc.shape), cf_lu=lf, cf_piv=piv)
+    tmp = path + f".tmp{os.getpid()}.npz"
+    np.savez(tmp, **d)
+    os.replace(tmp, path)
+
+
+def _load_k(path, pc):
+    with np.load(path, allow_pickle=False) as z:
+        n = int(z["n"])
+        if "B_data" in z.files:
+            B = sp.csc_matrix((z["B_data"], z["B_ind"], z["B_ptr"]), shape=(n, n))
+            lu = pc._factor(B)
+            del B
+        else:
+            L = sp.csc_matrix((z["L_data"], z["L_ind"], z["L_ptr"]), shape=(n, n))
+            U = sp.csc_matrix((z["U_data"], z["U_ind"], z["U_ptr"]), shape=(n, n))
+            lu = _TriLU(L, U, z["perm_r"], z["perm_c"])
+            del L, U
+        f = dict(lu=lu, dr=z["dr"], dc=z["dc"], wood=None)
+        if "Z" in z.files:
+            Vc = sp.csr_matrix((z["V_data"], z["V_ind"], z["V_ptr"]), shape=tuple(z["V_shape"]))
+            f["wood"] = (z["Z"], Vc, (z["cf_lu"], z["cf_piv"]))
+        rk = int(z["rk"])
+        return f, int(z["nnz"]), (None if rk < 0 else rk)
+
+
+def _get_k(pc, C, c, Om, k, cdt, cdir):
+    """(f, nnz_k, rk, how): cache hit -> load, else build (and save if caching)."""
+    if cdir:
+        mode = _mode()
+        p = os.path.join(cdir, f"k{k:03d}.{mode}.npz")
+        if os.path.exists(p):
+            try:
+                return _load_k(p, pc) + ("hit",)
+            except Exception as e:                   # noqa: BLE001 -- corrupt entry: rebuild, announced
+                _log(f"cache entry {p} unusable ({e!r}); rebuilding k={k}")
+        f, nk, rk = pc._build_k(C, c, Om, k, cdt, want_B=(mode == "matrix"))
+        _save_k(p, f, nk, rk, mode)
+        f.pop("B", None)
+        return f, nk, rk, "built+saved"
+    f, nk, rk = pc._build_k(C, c, Om, k, cdt)
+    return f, nk, rk, "built"
+
+
+def _evict(cache, prefix, keep):
+    """keep the newest GAL_PC_CACHE_KEEP (default 3) entries of this size (by mtime); delete older ones."""
+    import shutil
+    n = int(os.environ.get("GAL_PC_CACHE_KEEP", "3"))
+    try:
+        ds = [os.path.join(cache, d) for d in os.listdir(cache) if d.startswith(prefix)]
+    except OSError:
+        return
+    ds = [d for d in ds if os.path.isdir(d) and os.path.exists(os.path.join(d, "meta.json")) and d != keep]
+    ds.sort(key=os.path.getmtime, reverse=True)
+    for d in ds[max(0, n - 1):]:
+        _log(f"cache evict {d}")
+        shutil.rmtree(d, ignore_errors=True)
+
+
+# ============================================================================ memory guard
+def _mem_limit_gb():
+    v = os.environ.get("GAL_PC_PROCS_MEMCAP_GB")
+    if v:
+        return float(v)
+    for p in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
+        try:
+            s = open(p).read().strip()
+            if s != "max" and int(s) < 1 << 60:
+                return int(s) / 1e9
+        except (OSError, ValueError):
+            pass
+    with open("/proc/meminfo") as fh:
+        for line in fh:
+            if line.startswith("MemTotal"):
+                return int(line.split()[1]) * 1024 / 1e9
+    return 64.0
+
+
+def _rss_gb(pid="self"):
+    try:
+        with open(f"/proc/{pid}/status") as fh:
+            for line in fh:
+                if line.startswith("VmRSS"):
+                    return int(line.split()[1]) * 1024 / 1e9
+    except OSError:
+        pass
+    return 0.0
+
+
+def _uss_gb():
+    """private (unshared) memory of this process: what a forked worker really adds."""
+    try:
+        tot = 0
+        with open("/proc/self/smaps_rollup") as fh:
+            for line in fh:
+                if line.startswith(("Private_Clean", "Private_Dirty")):
+                    tot += int(line.split()[1])
+        return tot * 1024 / 1e9
+    except OSError:
+        return _rss_gb()
+
+
+def proc_guard(pc, procs, K):
+    """Largest P <= procs (and <= K+1) with  parent RSS + lu + woodbury + work + P * (assembly + LU_k
+    transient + GAL_PC_PROCS_OVH_GB) <= 0.85 * limit.  Returns (P, table-string).  P only changes speed."""
+    import gal_pc
+    d = gal_pc.pc_memory_gb(pc.size, pc.bm, dtype=pc.dtype, mode="oseen", detail=True)
+    ovh = float(os.environ.get("GAL_PC_PROCS_OVH_GB", "1.0"))
+    per = d["assembly"] + d["lu"] / (K + 1) + ovh           # a factorising worker's transient (SuperLU growth ~ 1 LU_k)
+    base = _rss_gb() + d["lu"] + d["woodbury"] + d["work"]
+    lim = 0.85 * _mem_limit_gb()
+    P = min(int(procs), K + 1)
+    while P > 1 and base + P * per > lim:
+        P -= 1
+    txt = (f"guard: parent RSS {_rss_gb():.2f} GB + model lu {d['lu']:.2f} + wood {d['woodbury']:.2f} + "
+           f"P x {per:.2f} (asm {d['assembly']:.2f} + LU_k {d['lu'] / (K + 1):.2f} + ovh {ovh:.2f}) "
+           f"<= 0.85 x {lim / 0.85:.1f} GB -> P = {P} (requested {procs})")
+    return P, txt
+
+
+# ============================================================================ worker pool
+def _worker(conn, pc, C, c, Om, ks, cdt, cdir, nthr):
+    try:
+        if nthr:                                     # GAL_PC_PROCS_THREADS; default: inherit the parent's BLAS threads
+            try:
+                import threadpoolctl
+                threadpoolctl.threadpool_limits(nthr)
+            except Exception:                        # noqa: BLE001
+                pass
+        fac = {}
+        for k in ks:
+            t = time.time()
+            f, nk, rk, how = _get_k(pc, C, c, Om, k, cdt, cdir)
+            fac[k] = f
+            conn.send(("built", k, nk, rk, how, time.time() - t, _uss_gb()))
+        pc.fac = [None] * (C.K + 1)
+        for k in ks:
+            pc.fac[k] = fac[k]
+        while True:
+            msg = conn.recv()
+            if msg is None:
+                break
+            conn.send({k: pc._solve_k(k, b) for k, b in msg})
+    except BaseException:                            # noqa: BLE001
+        try:
+            conn.send(("error", traceback.format_exc()))
+        except Exception:                            # noqa: BLE001
+            pass
+    finally:
+        conn.close()
+        os._exit(0)
+
+
+class OseenPool:
+    """Persistent fork pool holding the per-k factors (harmonics dealt round-robin, largest-first)."""
+
+    def __init__(self, pc, C, c, Om, procs, cdt, cdir):
+        import multiprocessing as mp
+        ctx = mp.get_context("fork")
+        K = C.K
+        order = list(range(K + 1))                   # k = 0 carries the extra drag rank: first
+        self.owner = {}
+        groups = [[] for _ in range(procs)]
+        for i, k in enumerate(order):
+            groups[i % procs].append(k)
+            self.owner[k] = i % procs
+        nthr = int(os.environ.get("GAL_PC_PROCS_THREADS", "0") or 0)   # 0 = inherit (bitwise == sequential path)
+        self.conns, self.procs = [], []
+        sys.stdout.flush(); sys.stderr.flush()
+        for g in groups:
+            a, b = ctx.Pipe()
+            p = ctx.Process(target=_worker, args=(b, pc, C, c, Om, g, cdt, cdir, nthr), daemon=True)
+            p.start()
+            b.close()
+            self.conns.append(a); self.procs.append(p)
+        self.groups = groups
+
+    def gather_build(self, K):
+        nnz, rank, info = 0, {}, {}
+        left = K + 1
+        from multiprocessing.connection import wait
+        live = list(self.conns)
+        while left:
+            for cn in wait(live):
+                try:
+                    msg = cn.recv()
+                except EOFError:
+                    self.close()
+                    raise RuntimeError("gal_pc_par: a PC worker died during the build (OOM kill?)")
+                if msg[0] == "error":
+                    self.close()
+                    raise RuntimeError("gal_pc_par: worker failed:\n" + msg[1])
+                _, k, nk, rk, how, dt, rss = msg
+                nnz += nk
+                if rk is not None:
+                    rank[k] = rk
+                info[k] = (how, dt, rss)
+                left -= 1
+        return nnz, [rank[k] for k in sorted(rank)], info
+
+    def solve(self, bs):
+        """bs {k: b_k} -> {k: y_k}; all requests are sent before any reply is read (workers run concurrently)."""
+        per = [[] for _ in self.conns]
+        for k, b in bs.items():
+            per[self.owner[k]].append((k, b))
+        for cn, lst in zip(self.conns, per):
+            cn.send(lst)
+        out = {}
+        for cn in self.conns:
+            r = cn.recv()
+            if isinstance(r, tuple) and r and r[0] == "error":
+                raise RuntimeError("gal_pc_par: worker failed:\n" + r[1])
+            out.update(r)
+        return out
+
+    def close(self):
+        for cn in self.conns:
+            try:
+                cn.send(None)
+            except Exception:                        # noqa: BLE001
+                pass
+        for p in self.procs:
+            p.join(timeout=10)
+            if p.is_alive():
+                p.terminate()
+        for cn in self.conns:
+            try:
+                cn.close()
+            except Exception:                        # noqa: BLE001
+                pass
+        self.conns, self.procs = [], []
+
+    def __del__(self):
+        try:
+            self.close()
+        except Exception:                            # noqa: BLE001
+            pass
+
+
+# ============================================================================ entry point (gal_pc.OseenPC.refresh)
+def build_oseen(pc, C, c, Om, x, procs, cache, cdt):
+    """Fill pc.fac (in-process) or pc.pool (workers).  Returns (nnz, woodbury ranks) as the sequential path."""
+    import gal_pc
+    K = C.K
+    t0 = time.time()
+    cdir = ""
+    if cache:
+        key, meta = cache_key(pc, C, x, Om)
+        cdir = os.path.join(cache, f"{pc.size.replace(',', '_')}_{key}")
+        os.makedirs(cdir, exist_ok=True)
+        mp_ = os.path.join(cdir, "meta.json")
+        if not os.path.exists(mp_):
+            with open(mp_ + ".tmp", "w") as fh:
+                json.dump(meta, fh, indent=1, default=str)
+            os.replace(mp_ + ".tmp", mp_)
+        _evict(cache, pc.size.replace(',', '_') + "_", keep=cdir)
+        nhit = sum(os.path.exists(os.path.join(cdir, f"k{k:03d}.{_mode()}.npz")) for k in range(K + 1))
+        _log(f"cache {cdir}: {nhit}/{K + 1} harmonics present")
+    P = 1
+    if procs > 1:
+        P, txt = proc_guard(pc, procs, K)
+        _log(txt)
+        if P < procs:
+            _log(f"NOTE: GAL_PC_PROCS={procs} lowered to {P} by the memory guard (speed only; PC unchanged)")
+    if P > 1:
+        # warm gal_jac._probe_R's memo (installed by gal_pc._ProbeMemo) once, in the parent, so the forked
+        # workers inherit it instead of each recomputing it
+        if getattr(gal_pc.J, "_probe_R", None) is not None:
+            gal_pc.J._probe_R(C, Om)
+        pool = OseenPool(pc, C, c, Om, P, cdt, cdir)
+        try:
+            nnz, rank, info = pool.gather_build(K)
+        except BaseException:
+            pool.close()
+            raise
+        pc.pool = pc_pool = pool
+        pc.fac = None
+        hows = {h for h, _, _ in info.values()}
+        _log(f"pool P={P}: {K + 1} harmonics ({','.join(sorted(hows))}) in {time.time() - t0:.1f}s; "
+             f"per-k max {max(d for _, d, _ in info.values()):.1f}s; worker private mem (USS) max "
+             f"{max(r for _, _, r in info.values()):.2f} GB; groups {pc_pool.groups}")
+        return nnz, rank
+    nnz, rank = 0, []
+    hows = []
+    for k in range(K + 1):
+        f, nk, rk, how = _get_k(pc, C, c, Om, k, cdt, cdir)
+        nnz += nk
+        pc.fac.append(f)
+        hows.append(how)
+        if rk is not None:
+            rank.append(rk)
+    _log(f"in-process: {K + 1} harmonics ({','.join(sorted(set(hows)))}) in {time.time() - t0:.1f}s")
+    return nnz, rank
+
+
+# ============================================================================ GAL_FAST_EVAL (matvec, item 3)
+def install_fast_eval():
+    """Memoise gal_basis eval(r, d) and Core.test_fields(r) -- pure functions of the quadrature chunk r --
+    so jac_action stops re-evaluating the radial basis (polyval/polyder) and the test fields every call.
+    Keyed on (id(owner), d, r.tobytes()) with a bounded dict.  Returns True if installed."""
+    import gal_core as gc
+    Core = gc.Core
+    if getattr(Core, "_fast_eval", False):
+        return True
+    orig_tf = Core.test_fields
+    memo_tf = {}
+    cap = float(os.environ.get("GAL_FAST_EVAL_GB", "2.0")) * 1e9      # memo byte cap (cleared when exceeded)
+    used = [0]
+
+    def test_fields(self, r):
+        key = (id(self), r.shape, hashlib.sha1(np.ascontiguousarray(r).tobytes()).digest())
+        v = memo_tf.get(key)
+        if v is None:
+            v = orig_tf(self, r)
+            nb = sum(a.nbytes for a in v)
+            if used[0] + nb > cap:
+                memo_tf.clear()
+                used[0] = 0
+            used[0] += nb
+            for a in v:
+                a.setflags(write=False)
+            memo_tf[key] = v
+        return v
+    Core.test_fields = test_fields
+    try:
+        import gal_basis as gb
+        cls = gb.RadialBasis
+        orig_ev = cls.eval
+        memo_ev = {}
+
+        def eval_(self, r, d=0, *a, **kw):
+            if a or kw or not isinstance(r, np.ndarray):
+                return orig_ev(self, r, d, *a, **kw)
+            key = (id(self), int(d), r.shape, hashlib.sha1(np.ascontiguousarray(r).tobytes()).digest())
+            v = memo_ev.get(key)
+            if v is None:
+                if len(memo_ev) > 16384:
+                    memo_ev.clear()
+                v = orig_ev(self, r, d)
+                v.setflags(write=False)
+                memo_ev[key] = v
+            return v
+        cls.eval = eval_
+    except Exception as e:                           # noqa: BLE001
+        _log(f"fast eval: basis memo not installed ({e!r})")
+    Core._fast_eval = True
+    return True
```

### tests/test_pc_speed.py (new file)

```diff
--- /dev/null
+++ scripts/gal/tests/test_pc_speed.py
@@ -0,0 +1,113 @@
+"""v61 gal_pc speed flags (GAL_PC_PROCS / GAL_PC_CACHE / GAL_FAST_EVAL): equality tests + pod benchmark.
+    python3 tests/test_pc_speed.py local [SIZE]          flags OFF vs ON on a synthetic wake state (default 8,8,24,3)
+    python3 tests/test_pc_speed.py bench SIZE SEED OUT   ONE oseen PC build with the CURRENT env; times build, apply,
+                                                        matvec; saves P.apply(v) for fixed v to OUT (.npz)
+    python3 tests/test_pc_speed.py compare A.npz B.npz   max rel diff of the saved PC actions (and matvecs)
+See /root/cyl/prod/final_proof/280_SPEEDUP_PC.md."""
+import sys, os, time, json, shutil, tempfile
+HERE = os.path.dirname(os.path.abspath(__file__))
+sys.path.insert(0, os.path.dirname(HERE)); sys.path.insert(0, HERE); sys.path.append('/root/cyl/prod')
+import warnings; warnings.simplefilter('ignore')
+import numpy as np
+
+
+def _mk(x, size, **kw):
+    import gal_pc
+    return gal_pc.make_pc(x, size, memcap_gb=float(os.environ.get("GAL_PC_MEMCAP_GB", "60")), mode='oseen', **kw)
+
+
+def local(size="8,8,24,3"):
+    import test_pc as T, gal_pc
+    x = T.wake_state(size, a1=0.6)
+    V = np.random.default_rng(7).standard_normal((3, len(x)))
+    cd = tempfile.mkdtemp(prefix="pccache_")
+
+    def run(label, env):
+        for k in ("GAL_PC_PROCS", "GAL_PC_CACHE"):
+            os.environ.pop(k, None)
+        os.environ.update(env)
+        t = time.time(); P = _mk(x, size, verbose=False); tb = time.time() - t
+        Y = np.array([P.apply(v) for v in V]); P.close()
+        print(f"  {label:22s} build {tb:6.2f}s", flush=True)
+        return Y
+    ref = run("OFF", {})
+    worst = 0.0
+    for lab, env in (("PROCS=2", {"GAL_PC_PROCS": "2"}), ("CACHE miss", {"GAL_PC_CACHE": cd}),
+                     ("CACHE hit", {"GAL_PC_CACHE": cd}), ("PROCS=2+CACHE hit", {"GAL_PC_PROCS": "2", "GAL_PC_CACHE": cd})):
+        Y = run(lab, env)
+        e = np.max(np.abs(Y - ref)) / np.max(np.abs(ref)); worst = max(worst, e)
+        print(f"     max rel diff vs OFF {e:.2e}  bitwise={np.array_equal(Y, ref)}")
+        assert e <= 1e-12, lab
+    for k in ("GAL_PC_PROCS", "GAL_PC_CACHE"):
+        os.environ.pop(k, None)
+    shutil.rmtree(cd, ignore_errors=True)
+    # GAL_FAST_EVAL: matvec identical with the memo installed (installed for the rest of this process)
+    J = gal_pc.J
+    m0 = np.array([J.jac_action(x, v, size) for v in V])
+    import gal_pc_par; gal_pc_par.install_fast_eval()
+    m1 = np.array([J.jac_action(x, v, size) for v in V])
+    e = np.max(np.abs(m1 - m0)) / np.max(np.abs(m0))
+    print(f"  FAST_EVAL matvec max rel diff {e:.2e} bitwise={np.array_equal(m0, m1)}"); assert e <= 1e-12
+    print(f"OK (worst PC diff {worst:.2e})")
+
+
+def bench(size, seed, out):
+    import gal_core as gc, gal_pc
+    z = np.load(seed, allow_pickle=False)
+    x = z["x"].copy()
+    meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
+    Re = float(meta.get("Re", meta.get("Re_target", gc.RE)))
+    if "GAL_RE" not in os.environ and hasattr(gc, "set_re") and abs(Re - gc.RE) > 0:
+        gc.set_re(Re)
+    try:
+        import gal_bc
+        anc = meta.get("dtn_anchor")
+        gal_bc.set_dtn_anchor(float(anc) if anc is not None else None)
+        if anc is None:
+            gal_bc.set_dtn_anchor(float(gal_bc.dtn_anchor(float(x[-1]))))
+        print(f"DtN anchor {gal_bc.get_dtn_anchor()}  Re {gc.RE}  R {gc.RDOM}", flush=True)
+    except ImportError:
+        pass
+    gc.set_phase_ref(size, gc.unpack_x(x, size)[0])
+    flags = {k: v for k, v in os.environ.items() if k.startswith(("GAL_PC", "GAL_FAST", "OPENBLAS", "OMP", "GAL_THREADS"))}
+    print("env", flags, flush=True)
+    t = time.time(); P = _mk(x, size, verbose=True); tb = time.time() - t
+    v = np.random.default_rng(7).standard_normal(len(x))
+    ta = []
+    for _ in range(3):
+        t = time.time(); y = P.apply(v); ta.append(time.time() - t)
+    J = gal_pc.J
+    tm = []
+    for _ in range(2):
+        t = time.time(); mv = J.jac_action(x, v, size); tm.append(time.time() - t)
+    peak = None
+    for p in ("/sys/fs/cgroup/memory.peak", "/sys/fs/cgroup/memory/memory.max_usage_in_bytes"):
+        try:
+            peak = int(open(p).read()) / 1e9; break
+        except (OSError, ValueError):
+            pass
+    P.close()
+    print(f"BENCH size={size} build {tb:.1f}s  apply {np.median(ta):.2f}s  matvec {np.median(tm):.2f}s  "
+          f"lu_nnz {P.report['lu_nnz']:.3g}  cgroup peak {peak} GB", flush=True)
+    np.savez(out, y=y, mv=mv, build=tb, apply=np.median(ta), matvec=np.median(tm), env=json.dumps(flags))
+
+
+def compare(a, b):
+    A, B = np.load(a), np.load(b)
+    for key in ("y", "mv"):
+        e = np.max(np.abs(A[key] - B[key])) / np.max(np.abs(A[key]))
+        print(f"{key}: max rel diff {e:.3e}  bitwise={np.array_equal(A[key], B[key])}")
+    for key in ("build", "apply", "matvec"):
+        print(f"{key}: {float(A[key]):.2f}s -> {float(B[key]):.2f}s  (x{float(A[key]) / max(float(B[key]), 1e-9):.1f})")
+
+
+if __name__ == "__main__":
+    cmd = sys.argv[1] if len(sys.argv) > 1 else "local"
+    if cmd == "local":
+        local(*sys.argv[2:3])
+    elif cmd == "bench":
+        bench(*sys.argv[2:5])
+    elif cmd == "compare":
+        compare(*sys.argv[2:4])
+    else:
+        print(__doc__); sys.exit(2)
```
