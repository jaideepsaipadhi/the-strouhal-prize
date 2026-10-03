# 279 — Newton speed-up at R=200 (19,14,48,16): Ω-column audit and a persistent deflation space

Status: patch delivered behind env flags (default OFF, behaviour unchanged). **The proposed root cause is refuted locally.**
The stall at 19,14,48,16 is still unexplained.

## 1. Findings

### 1.1 The "frozen DtN anchor breaks ∂F/∂Ω" diagnosis does not apply to this run
- **At M = 48 the anchor is not used at all.** `gal_bc.resolve_dtn` picks row B = *symbol* when M < 350 (auto mode;
  the log prints `[gal_bc] row-B DtN = symbol (auto; M=48, threshold 350)`). `dtn_anchor` appears only in
  `_ExactBasis.factor` (exact mode) and in the `gal_bc_k1patch` correction. The "DtN Omega anchor for the final
  solve: …" line gal_newton prints in symbol mode is a recorded value that nothing reads (POD_RUNBOOK §5b says this too).
- **The Jacobian already has a consistent Ω column.** `gal_jac.jac_array` / `_domega` add `dOm * _rows_dOmega(...)`, a
  central FD (h = 1e-6) of the *actual* trace-row hook in Ω. `_rows_use_omega()` is True because
  `gal_core.Core.residual` sets `Omega_current`. In frozen exact mode F is smooth in Ω
  (`L = L0(Oa) + A((g(Ω) − g(Oa))·VrS_vis)`), and the FD column differentiates exactly that F.
- **Measured** (`jac_action` against a central FD of `gal_core.residual`, relative 2-norm error):

| case | Ω direction | random field dir. | both |
|---|---|---|---|
| R=100, 8,6,24,2, symbol, seed n1.npz restricted | 1.9e-11 | 2.6e-16 | 2.3e-16 |
| **R=200, 19,14,48,2** (pod p, M, E; K=2), symbol | 5.9e-11 (h=1e-4) | 2.1e-16 | 2.4e-16 |
| R=100, 8,6,24,2, **exact DtN, frozen anchor 0.442** | 9.3e-11 | 2.7e-15 | 3.1e-15 |
| same at the converged Ω = 0.4558 (≠ anchor 0.441) | 8.2e-09 | 1.1e-12 | 1.2e-11 |

- **Newton is quadratic with λ = 1 in every mode tested** (R=100, 8,6,24,2, seed = converged root + 1 % random
  perturbation, Ω + 1 %). Sequence without the flag: `8.0 → 7.2e-1 → 5.2e-3 → 6.9e-5 → 8.8e-9 → 3.9e-11`. In
  exact-DtN mode with the anchor frozen at 0.46 (the root sits at Ω = 0.5004, 0.04 from the anchor), all steps
  also have λ = 1: `8.0 → 4.6 → 1.4 → 2.5e-1 → 1.5e-2 → 5.2e-5 → 1.6e-9 → 4.5e-11`.

Conclusion: fixing ∂F/∂Ω will not remove the damping at 19,14,48,16. Other causes are still possible. I did not
test them because the target size cannot run on this 2-CPU container:
- genuine nonlinearity or a far-from-root start (|R| ≈ 0.06 at R=200 is not small relative to the step);
- EW forcing eta up to 0.5 combined with a time-mean Oseen PC at K=16. A poor inexact step can come out as
  λ < 1, and after λ < 0.25 the policy resets the deflation space;
- the **k1 patch** (`gal_bc_k1patch`, doc 224), if the pod run uses it: its correction takes
  `gal_bc.dtn_anchor(Ω)`, which is piecewise constant on the 1e-3 grid when *unfrozen*. gal_jac's FD column
  then sees 0, but F jumps at cell edges. With a frozen anchor it is consistent. A local check timed out (building
  the k1 operators takes more than 2 min here), so this is untested.

**Diagnostic to run on the pod first** (cheap, decisive): compare J·e_Ω with the FD at the current iterate.
```
cd /workspace/scripts/gal && GAL_R=200 python3 - <<'EOF'
import sys, numpy as np; sys.path.insert(0,'.')
import gal_newton as gn, gal_core as gc, gal_jac as gj
S='19,14,48,16'; gn.set_re(float(__import__('os').environ.get('GAL_RE','65')))
x,m,a=gn.load_checkpoint('/workspace/R200_19_14_48_16c.npz',arrays=True)
gc.set_phase_ref(S, gc.unpack_x(a.get('xref',x),S)[0])
v=np.zeros_like(x); v[-1]=1; h=1e-6*abs(x[-1])
fd=(gc.residual(x+h*v,S)-gc.residual(x-h*v,S))/(2*h); Jv=gj.jac_action(x,v,S)
print('Omega col rel err', np.linalg.norm(Jv-fd)/np.linalg.norm(fd))
EOF
```
(Prefix with `python3 gal_bc_k1patch.py`-style patching / `GAL_DTN_ANCHOR=<meta dtn_anchor>` if the production run used them.)
If this prints ≲1e-6, the Ω column is not the problem there either.

### 1.2 Deflation space discarded on restart: confirmed, fixed behind a flag
`newton_krylov` creates `Deflation(defl_k)` empty on every start. It also calls `defl.reset()` on every PC refresh
(age, GMRES over budget, failed line search, λ < 0.25). The save/load below covers restarts only. The in-run resets
after damped steps are unchanged.

## 2. The patch (`gal_newton.py` + new `gal_newton_ext.py`; original kept as `gal_newton.py.bak_v61`)

Flags (all OFF by default):
- `GAL_OMEGA_COL=1`: the Ω column of J is recomputed as a central FD of the full residual in Ω. The step is
  `GAL_OMEGA_COL_H` (default 1e-6) · max(|Ω|, 1), and the column is cached per iterate, costing 2 residual evaluations
  per Newton step. The anchor is left as it is, so the column differentiates the same F that Newton drives to zero.
  Provided as a safety net and an A/B test; it gives the same Jacobian as the existing column to 1e-10.
- `GAL_DEFL_SAVE=path`: after every GMRES solve, Z, Y and the meta fields n, size, Ω, Re and it are written
  atomically to `path` (.npz, about 16·n·k bytes; at n ≈ 4e5 and k = 60 that is about 0.4 GB).
- `GAL_DEFL_LOAD=path`: at newton_krylov start, Z is loaded if n and size match (otherwise it is ignored and logged),
  then re-orthonormalised. **Y = (J P) Z is recomputed with the fresh PC** (k matvecs). Set `GAL_DEFL_STALE_Y=1` to reuse
  the saved Y instead.

```diff
--- gal_newton.py.bak_v61
+++ gal_newton.py
@@ -293,7 +293,11 @@
             if "r" not in r0:
                 r0["r"] = gal_core.residual(xs, size)
             return gal_core.residual(x, size) - r0["r"]
-    return Problem(res, lambda x, v: gal_jac.jac_action(x, v, size), pc,
+    jac = lambda x, v: gal_jac.jac_action(x, v, size)
+    import gal_newton_ext as _ext                    # v61 opt-in extensions (env flags, default OFF)
+    if _ext.omega_col_on():
+        jac = _ext.wrap_jac_omega_col(res, jac)
+    return Problem(res, jac, pc,
                    getattr(gal_core, "diagnostics", None) and (lambda r: gal_core.diagnostics(r, size)),
                    getattr(gal_core, "drag", None) and (lambda x: gal_core.drag(x, size)))
 
@@ -495,6 +499,10 @@
     n = x.size
     pc = prob.make_pc(x) if prob.make_pc else _IdentityPC()
     defl = Deflation(defl_k)
+    import gal_newton_ext as _ext                    # v61: GAL_DEFL_SAVE / GAL_DEFL_LOAD (default OFF)
+    _dsave, _dload = os.environ.get("GAL_DEFL_SAVE"), os.environ.get("GAL_DEFL_LOAD")
+    if _dload:
+        _ext.defl_load(_dload, defl, n, dict(meta or {}), lambda y: prob.jac(x, pc.apply(y)), log=log)
     if pc_budget_it is None:
         pc_budget_it = gmres_maxiter
     pc_age, t_start = 0, time.time()
@@ -561,6 +569,9 @@
                 log(f"          GMRES over budget (its={cnt[0]}, rel={lres:.2e}, eta={eta:.2e}, "
                     f"pc_age={pc_age}) -> preconditioner refresh")
                 mg.check('before PC refresh'); pc.refresh(x); pc_age = 0; pcs = "refresh(gmres)"; defl.reset()
+            if _dsave:
+                try: _ext.defl_save(_dsave, defl, n, dict(meta, it=it), x)
+                except OSError as e: log(f"          GAL_DEFL_SAVE failed: {e}")
             if lres > 0.99:
                 if checkpoint: ck(checkpoint + ".stall.npz", it)
                 raise NewtonStall(f"it {it}: GMRES made no progress (rel lin res {lres:.2e}, "
```
`gal_newton_ext.py`: the full source is in scripts/gal (about 100 lines).

## 3. Tests (local: 2 CPUs, GAL_R=100, 8,6,24,2, n = 4027, Re 65)
- **Flags OFF:** `tests/test_newton.py` 16/16 pass.
- **(a) matvec vs FD, GAL_OMEGA_COL=1:** Ω direction 1.5e-10 (symbol) and 8.0e-9 (exact, frozen); field 1e-14; both 2e-13.
  This matches the flag-OFF numbers (1.2e-10, 8.0e-9).
- **(b) Newton from a perturbed root, GAL_OMEGA_COL=1:** λ = 1 on every step, quadratic:
  `8.03 → 7.19e-1 → 5.22e-3 → 6.87e-5 → 1.04e-8 → 4.57e-11`. This is identical to flag OFF (steps 1–3 agree to 3 digits).
- **(c) Deflation persistence:** a run saved at it 2 (12 vectors), then resumed three ways:

| resume | GMRES its at it 3 / 4 / 5 |
|---|---|
| no load | 60 / 53 / 48 |
| GAL_DEFL_LOAD (Y recomputed) | 52 / 53 / 45 |
| GAL_DEFL_LOAD, stale Y | 52 / 52 / 46 |

  A mismatched n is detected and ignored. The gain is modest at this size (about 13 % on the first step after a
  restart). At the pod size, where the saved space holds about 31 vectors, the gain should be larger but is not measured.

## 4. Pod commands
Patch tarball: `/root/cyl/prod/final_proof/gal_newton_v61_patch.tar.gz` (gal_newton.py and gal_newton_ext.py).
```
cd /workspace/scripts/gal
cp -p gal_newton.py gal_newton.py.bak_v61                # keep the original
tar xzf /workspace/gal_newton_v61_patch.tar.gz -C /workspace/scripts/gal   # after copying the tarball to /workspace
python3 -c "import gal_newton, gal_newton_ext; print('ok')"
# (optional) run the §1.1 Omega-column diagnostic first

# relaunch (new --out; seed = c checkpoint, or ...16b.npz). Add the same prefix/env as the original run
# (e.g. `python3 gal_bc_k1patch.py gal_newton.py ...` and GAL_K1_D if the k1 patch was used; --dtn-anchor as before).
export GAL_R=200 GAL_RE=65
GAL_PC_MODE=oseen GAL_PC_BM=1 GAL_PC_CAP_GB=45 \
GAL_OMEGA_COL=1 GAL_DEFL_SAVE=/workspace/R200_19_14_48_16d.defl.npz GAL_DEFL_LOAD=/workspace/R200_19_14_48_16d.defl.npz \
nohup python3 gal_newton.py --seed /workspace/R200_19_14_48_16c.npz --size 19,14,48,16 \
   --out /workspace/R200_19_14_48_16d.npz --maxit 30 --tol 1e-10 --memcap 60 --threads 64 \
   --gmres-restart 300 --defl-k 60 > /workspace/R200_19_14_48_16d.log 2>&1 &
```
If it stops, rerun **the identical command**. It resumes from `…16d.npz`, and LOAD picks up the last saved space
(the first run finds no file and starts empty). To A/B-test the Ω column, run with `GAL_OMEGA_COL=0`. It should make
no difference (§1.1).

Rollback: `cp -p gal_newton.py.bak_v61 gal_newton.py` (gal_newton_ext.py is only imported and does nothing with the
flags unset).
