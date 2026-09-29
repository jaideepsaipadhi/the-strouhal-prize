# REVIEW2 — hostile review of the unattended pod pipeline (2026-09-28)

Scope: gal_dns → projection → gal_newton (+ gal_pc oseen) → gal_core/gal_jac/gal_bc → gal_checks, run_gal.sh, bundle.sh.
I only read the code; I changed nothing. Line numbers are from the files as of ~16:20. Another agent was editing
run_gal.sh, bundle.sh and gal_checks.py at the time, so re-check those.

## Test suite (`pytest tests/`, 2-core box shared with other jobs)
**74 passed, 1 failed, 182 s.** The failure was `test_newton.py::test_real_galerkin_quadratic`: NewtonStall with
|R| 4.2e-2 → 3.5e-2 over 4 steps. It **passes when run alone (1.9 s) and when test_newton.py runs by itself
(15/15, 82 s)**. It also passed after test_pc.py or test_jac.py in the same process. I could not reproduce it. It is
either order-dependent leaked global state (gal_core.PHASE_REF / _CACHE / RE, gal_bc frozen DtN mode, gal_pc
defaults) or a module that was edited while the suite ran.
Slowest tests: test_pc::test_oseen 27 s, test_newton::test_gmres_deflation_recycling 21 s,
test_jac::test_border_and_lemmaB 21 s, test_newton::test_prolong_radial_layouts 17 s, test_pc::test_fill_model 17 s.
Warning: `gal_dns.py:554` "invalid value encountered in multiply" in test_lift_dae_unstable (that test expects the
blow-up). Fix: the docstring of test_real_galerkin_quadratic says Re=10, but the test never sets Re. Pin Re,
GAL_PC_MODE and the phase ref inside the test, and add a fixture that resets gal_core._CACHE/PHASE_REF between modules.

---
## BLOCKER

**B1. doc80 x̄ cannot be read by gal_core, so the proof residual cannot be evaluated on it.**
`gal_dns.py:1429-1430` (and `gal_seed_spec.py:625`) label a doc80 output as size `"28,<deg>,M,K"`, i.e. `"28,64,603,25"`.
`gal_core._core_for` (`gal_core.py:248-266`) always builds `uniform_geometric(28)` at p=64. That basis has n=1737
without lift. doc80 has n=1452 with lift, different nodes and per-element p. gal_newton `--seed`, `prolong_gal`,
gal_checks and `gal_dns --prolong` all go through `unpack_x`. At M=603, K=25 this gives
`reshape(-1,1737)` of 30779·1452 entries, which is a ValueError crash. At other (M,K) where the length happens to
divide, the coefficients would be silently scrambled. Also, doc80 output carries the lift element by default
(`make_basis(...,lift=None)` → lift), while gal_core defaults to GAL_LIFT=0. So even with the nodes fixed, lift
must be made consistent.
*Fix:* make the layout part of the size key. Accept `doc80,M,K` (or `layout=` in meta) in `gal_core.size_str/_core_for/
make_basis` using `RadialBasis.from_layout`, with lift decided from meta. `unpack_x` must assert
`len(x)-1 == fixS_dim*C.n`. gal_dns/gal_seed_* must write that key and never write "28,64,…" for doc80.
gal_newton must refuse a seed whose `meta.n_radial` ≠ `Core.n`.

**B2. Production Newton at doc80 M=603 K=25 does not fit in 71 GB. This is not a tuning problem.**
n ≈ 4.47e7. `gmres_defl` allocates `V = np.empty((restart+1, n))` (`gal_newton.py:400`): at restart 300 that is
**107 GB**. `Core.residual` (the same pass also runs for every J·v) builds `test_fields(r)` per chunk as
(2M+1)·chunk·n complex arrays. With chunk = npts = 2·64+6 = 134 that is ≈3.8 GB each, and ~6–8 of them are live
(Ar, At, z, z1, P0..P3 broadcasts), so ≈25–30 GB transient per residual. The API itself estimates ~1e12 flops per
full residual ("hours"). One Newton step at 100+ GMRES iterations is therefore days of work. The oseen PC at
doc80 is also modelled at 5.3 TB (API). MemGuard will stop this cleanly (exit 3). It will not produce an x̄.
*Fix:* decide the stage-3 size now (for example M≲200 or a matrix-free inner solver). Add a hard pre-flight in
gal_newton that raises before the first GMRES when 8n(restart+13+4k) + residual transient > cap. Cache
`test_fields` per chunk across calls only if memory allows. Otherwise reduce chunk to ~8 at large M
(`Core(chunk=)`), since the chunk is currently tied to npts.

**B3. run_gal.sh is out of step with the pipeline described in the task** (`run_gal.sh:25-31,125-145`):
- There is no gal_dns stage, and stage 0 is FreeFEM/spec. SIZE3 "28,64,603,25" is the uniform mesh, not doc80 (see B1).
- It does not set `GAL_PC_MODE=oseen`. The default `coupled` bm=full refuses at s1 (13–220 GB) and certainly at s2/s3
  (400 GB). The result is exit 4, which is handled only by the generic branch.
- It exports `OPENBLAS_NUM_THREADS=1` (`:30`). On 128 cores, gal_newton GMRES (CGS2 gemv on 301×n), SuperLU solves
  and dense Woodbury are single-threaded, so the run is ~50–100× slower than it needs to be. Pass `--threads`
  explicitly per stage.
- The memory estimate uses `GMRES_RESTART=60` (`:28`) but gal_newton runs restart 300, deflation 60. The estimate
  is 5× low, and it never passes `--gmres-restart`.
- Exit codes 4–8 (pc, continuation, input, signal, walltime) fall to the default branch. Walltime (8) and signal (7)
  are resumable and should not end as a generic failure.

## MAJOR

**M1. A DNS worker crash can hang the whole run.**
`gal_dns.py:904-906`: `self.bar.wait()` has no timeout. Suppose a worker is OOM-killed (SIGKILL, so its `except`
never runs and `bar.abort()` is never called) during `p2`. The surviving workers block at the barrier forever.
`_run_` (`:937`) calls `recv()` on the connections in order, so it blocks on the first live worker before it ever
reaches the dead one's EOFError. There is no progress and no exit, and the pod burns hours. A master death during
p2 likewise leaves orphans stuck at the barrier, holding GBs.
*Fix:* `bar.wait(timeout=T)` (for example 600 s). In the master, use `multiprocessing.connection.wait(conns + [p.sentinel ...],
timeout)`. If any sentinel fires, call `bar.abort()`, terminate all workers, save the checkpoint (hc is in shared
memory and still valid after p1), and exit with a distinct code. Add `prctl(PR_SET_PDEATHSIG, SIGKILL)` in `_loop`
so workers die with the master.

**M2. DNS signal handling.** `gal_dns.py:1176`: SIGTERM is caught only in the master, and only after the fork, so
workers keep the default action. A group-wide SIGTERM (k8s, timeout, `kill -- -pgid`) kills the workers first. The
master then fails in `_run_` with a RuntimeError/EOFError traceback instead of taking the clean checkpoint path.
The clean path exits 3, which collides with nothing documented but differs from gal_newton's 7. SIGINT and SIGHUP
are not handled.
*Fix:* ignore SIGTERM/SIGINT in the workers (`signal.signal(..., SIG_IGN)` in `_loop`). Have the master set the flag,
finish the step, checkpoint, `pool.close()`, and exit 7.

**M3. Thread oversubscription if threadpoolctl is missing.** `gal_dns.py:800-804` swallows the ImportError. Without
`--threads`, `_early_threads` sets nothing, so 120 forked workers each keep OpenBLAS/OMP = 128 threads. That is
about 15k threads, and each `lu.solve`/gemm then thrashes. (threadpoolctl 3.6 is installed here; the pod may
differ.)
*Fix:* before the fork (or unconditionally in `_early_threads` when `--workers` > 1), set
`OMP/OPENBLAS/MKL_NUM_THREADS=1` in the environment of the process that imports numpy. Give the master its own
count via threadpoolctl. Log the effective counts, and fail if threadpoolctl is missing and workers > 1.

**M4. Row B depends on the Ω-grid anchor, with jumps at cell edges.** `gal_bc.py:427-441`: X(k,Ω) = L0(Oa) +
visible-column correction, with Oa = round(Ω/1e-3)·1e-3. The residual jumps by up to ~5e-3 (weak directions) when
Ω crosses a cell edge (±5e-4). Newton/line-search trial points that straddle an edge see a discontinuous residual.
The Jacobian's Ω column (`gal_jac.py:115-124`, central FD h=1e-6) is garbage within 1e-6 of an edge. Also, a
"root" whose Ω lies near an edge may not exist at 1e-10. The final x̄ is still an exact near-root of exactly
this deterministic residual map, which is fine for the proof. The risk is to convergence.
*Fix:* for the final polish, freeze the anchor. Add an env/CLI `GAL_DTN_ANCHOR=<Ω_a>` that makes `dtn_anchor`
constant, set from the seed's Ω and recorded in checkpoint meta. gal_checks, defect_dd and the certificate must
read the same Ω_a. Use `boundary_rows_dOmega` (analytic) in gal_jac instead of the FD.

**M5. The DNS seed's Re is not trustworthy.** `gal_dns.py:1382` uses `os.environ.setdefault('GAL_RE', a.Re)`. If
the pod exported GAL_RE (run_gal does export it for Newton), `--Re 60` produces a DNS at Re 60 labelled with meta.Re
65 via gss (continuation start is then wrong). DNS resume (`:1066-1073`) checks M, n and elems but not Re,
`--rowb-dt` or `--dtn`, so a restart with changed physics continues silently from the other run's history.
*Fix:* force `os.environ['GAL_RE']=a.Re` or pass Re to `to_packed`. Store `Re, rowb_dt, dtn` in DNS meta and refuse
to resume on a mismatch.

**M6. gal_newton PC budget.** `gal_newton.py:238` hard-codes `4*60` (not `defl_k`). If headroom − workspace is
negative, `memcap_gb < 0`, make_pc raises, and you get exit 4 ("PC unavailable") instead of exit 3 (memory).
`OseenPC.refresh` (`gal_pc.py:492`) never re-checks the cap as usage grows over a long run. The old `self.fac` is
freed first, which is good, but the Woodbury Z and the J.block transients are rebuilt under whatever memory is
currently in use.
*Fix:* use `defl_k`. Clamp the budget and raise MemoryCapExceeded when it is ≤ 0. Call `mg.check` before refresh.

**M7. The m-coupled row-B capacitance in the DNS is built at k=0.** With `--rowb-dt` at M ≥ 350 (exact DtN),
`dense_blocks(1, ±1e-4)` goes through the anchor machinery at Ω≈0. The API says this is FD-consistent but untested
in a pooled production run. Run a 2-worker doc80 M=360 smoke test with `--rowb-dt` for about 2000 steps before
spending pod hours.

## MINOR
- `gal_newton.py:179` `save_checkpoint`: the tmp name `path+".tmp.npz"` has no pid, so two runs with the same `--out`
  collide. There is no directory fsync after `os.replace`, so a power loss can lose the rename. Use `.%d.tmp.npz`
  with the pid plus `os.fsync(dirfd)`. The same applies to `gal_dns.py:1051-1064`.
- `gal_dns.py:1235` `samples` is (Ns+1)·nm·n complex: 1.47 GB at doc80 M=603, K=25. It is saved uncompressed in every
  checkpoint during sampling (every `ck_every`=2000 steps), so disk I/O is ~1.5 GB per checkpoint.
- `gal_newton.py:697-698`: a checkpoint without `xref` resumes with the phase ref = current iterate. That still gives
  a valid root, just a different phase. Warn when this happens.
- gal_bc closure/cache key uses `Re = 2/core.nu`. For continuation this gives `52.49999999999999` ≠ 52.5, so
  separate Closure objects and cache files are built (cold rebuild ~40 s, duplicate 44 MB files). Round Re to 12
  significant digits in `closure_for` and `_cache_path`.
- `_ExactBasis._memo` has a FIFO cap of 160 entries. At K=25 each (Ω, Ω±h) triple is 75 entries plus 26 anchors.
  Each line-search Ω evicts entries, which costs mpmath K_n recomputes (3–5 s per new Ω). This is acceptable,
  but raise the cap to about 4·(K+1)+anchors.
- `gal_jac._apply_rows_lin` re-evaluates `hook(0,0)` on every J·v, and `_rows_dOmega` makes 2 more hook calls.
  Cache `const` per (x, Ω).
- DNS row A uses the drag EMA (τ=20), which leaves an O(1e-4) period-T ripple in the constraint. The effect is
  seed-only, and Newton removes it.
- DNS NaN detection with the pool checks only the traces every step and the full state every 50 steps. This is
  fine, but the `.blowup.npz` saved on detection is written from the (possibly NaN) ring.
- gal_checks `probe` builds `gal_pc.make_pc(x,size)` at the target size with the module defaults. In coupled mode
  it SKIPs above the cap. With `GAL_PC_MODE=oseen` it builds a multi-GB inexact PC, so the "implied correction"
  is not meaningful. The fine-size residual at s3 has the same cost/memory problem as B2.
- bundle.sh does not ship `_dtncache`, so the first pod run pays the cold DtN setup (~50 s per M). It also does not
  ship spec_core (SPEC_CORE_DIR). The checksum-failure branch of the heredoc prints a message but exits 0.
- Shared memory: the DNS uses anonymous `MAP_SHARED` mmaps. There are no /dev/shm files, so nothing leaks on a
  crash and the container /dev/shm size limit does not matter. This memory counts as cgroup shmem, and MemGuard
  (`memory.current − inactive_file`) sees it correctly. The mp.Barrier semaphores are unlinked immediately. No
  action is needed.
- cgroup reading (`gal_newton.py:46-90`): v2 then v1 is correct for a namespaced container. Without cgroupns
  (the root /sys/fs/cgroup has no memory.max), it falls back to MemTotal and own RSS only. Child processes and
  concurrent DNS workers are then invisible, so pass `--memcap` explicitly on the pod.

## Consistency of x̄ with gal_core (item 4): verdict
Within the gal_core layout (E,p,M,K uniform-geometric) the chain is consistent:
- Residual, Jacobian (gal_jac) and PC all resolve row B through `closure_for(M,R,2/ν)` / `resolve_dtn` (DtN mode
  frozen per process).
- `pack/unpack` are shared.
- `prolong_gal` goes through `P_S∘make_real`.
- The phase row is Riesz-dual to the seed.
- gal_checks recomputes the residual from scratch.

The gaps are B1 (doc80 layout and lift), M4 (Ω anchor, which must be recorded and reused by the certificate) and
M5 (Re label). No packing or Fix(S) bug was found in the code paths I read.
