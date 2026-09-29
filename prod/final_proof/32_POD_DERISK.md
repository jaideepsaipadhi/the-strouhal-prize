# 32 — Pod de-risking: finishing x̄, a coupled preconditioner, harmonic decay, sizing of the certified core

Scope: List II #1 (orbit), #3–4 (inverse / certified core). Everything below was tested in the sandbox at N = 24, K = 3–5
(each run < 60 s). Nothing was run at N = 72. Scripts are in `scripts/`.

## 1. Finishing the orbit — `finish_orbit.sh` + `finish_orbit.py`

`bash finish_orbit.sh [WORKDIR] [ORBIT] [N] [K] [PC]`. Defaults: `/workspace/orbit65v5`, `orbit65v5_FF2_N72_K8.npy`, 72, 8, harm2.

1. It refuses to run while `newton_ff2.py` is alive.
2. It copies `spec_pc2.py`, `finish_orbit.py`, `decay.py`, `symmetrise.py` and the patch into WORKDIR.
3. It backs up `spec_core.py` to `spec_core.py.pre_dealias` (once only), then applies `spec_core_dealias.patch`. This step is idempotent: it checks for the `DEALIASED` marker first.
4. `finish_orbit.py` does the following:
   - reports |R|, ‖x−Sx‖/‖x‖, St, drag and the residual location (G/F × k × wall/interior/ring) for the raw file;
   - projects P = (x+Sx)/2 and saves `*_FIXS.npy`;
   - runs Newton with a fresh `harm2` every step, keeping the phase functional fixed from the start iterate (as in newton_ff2);
   - saves `*_POL.npy` and `*_POL_phiref.npy` after every step that lowers |R|, and stops at the first step that does not.
5. `decay.py` runs on the result. The logs are `*_POL.log` and `*_POL_decay.log`.

**Sandbox test.** Workdir holding the unpatched prod `spec_core.py`, N24/K3 state with an asymmetric 1e-6 perturbation:
- patch applied, and skipped on the second run;
- ‖x−Sx‖/‖x‖ went from 1.6e-5 to 1.8e-16;
- Newton, save and decay all ran.

The state is not near a zero of the model, so this checks the mechanics only.

**Expectation on the pod.** The patch changes resid by the aliasing term (28: about 1e-8 relative). The saved 4.6e-6 iterate should then converge quadratically in 2–3 steps.

## 2. Harmonic-coupled preconditioner — `spec_pc2.py` ('harm2')

### Findings about 'harm'

Both findings come from the forward-operator comparison (assembled matrix · v against the FD Jacobian · v, per row family).

1. **'harm' is not the time-mean Jacobian of resid.** resid forms its products with the 3/2-dealiased `S.prod`, while PcHarm defaults to `dealias=False` (pointwise products).
   - At N24 the interior F rows were wrong by about 100%, even at a steady state.
   - With the φ-dealiased node operator the mismatch is 1e-12.
2. **The modelled wake closure is not resid's wake row.** PcHarm uses the modelled closure C_k, a full Poisson kernel with the m = 0 part included. resid uses `wake_Cm` for m ≠ 0 plus the exact convective/diffusive ring flux. The mismatch is O(1) in the G ring rows for odd k.

### Design

'harm2' is the exact Jacobian on harmonics 0..Kc (default Kc = K), restricted to Fix(S), written as one real dense matrix and factored in place (Fortran order) by `lu_factor`.
- **Unknowns:** y₀, then (Re z_k, Im z_k) for k = 1..Kc, per-harmonic φ-parity.
- **Diagonal blocks:** PcHarm raw blocks with `dealias=True`. The modelled C_k is removed and replaced by resid's `wake_Cm`.
- **Off-diagonal blocks:** the fluctuation advection for every base harmonic j ≠ 0, with exact truncated convolution in τ and the 3/2 rule in φ.
- **Wake ring flux:** exact for all j, including coupling across harmonics.
- **Border:** the 3×3 border is as in PcHarm.
- **Registration:** `import spec_pc2` registers it as `PCS['harm2']`.
- **Environment variables:** `PC2_KC` sets the core size; `PC_WORKERS` sets the parallel build.

**Exactness check.** On the dealias-patched model, the forward check agrees with the FD Jacobian to about 1e-11 absolute on rows of size 1e3, in every row family and every k. On the unpatched model the aliased flux breaks equivariance, so **harm2 requires the patch**. Without it: 245 its, rel 1.4e-3.

### GMRES iterations (right-preconditioned, `SN.linsolve`, gtol 1e-10; `test_pc2.py`)

| state (N24/Np25) | harm r60 | harm r300 | harm+dealias r300 | **harm2 r60** |
|---|---|---|---|---|
| old orbit prolonged to K3 (k=1 content 1/3 of mean) | 245 its, rel 6.5e-1 | 1205 its, rel 6.9e-2 (fail) | 603 its, conv. | **4 its, rel 7.5e-11** |
| same, K5 | – | – | – | **4 its, rel 1.8e-10** (matvec floor) |
| synthetic k=1,2 state, K3 | 245 its, rel 2.1e-2 | 230 its, conv. | 188 its, conv. | **4 its, rel 2.3e-12** |

**Newton on a manufactured zero** (F − F(x*), K3, start x* + 1% bump):
- **harm2:** 3 GMRES its per step, and |R| went 4.3e2 → 2.7e-2 → 1.3e-3 → 2.8e-7 → 2.6e-10, which is the floor; |x−x*| = 5e-11.
- **'harm':** GMRES hit the 367-its cap every step, the preconditioner went stale, and Newton stalled at |R| ≈ 7.6.

**Negative results.**
- **Two-level (Kc < K):** with Kc = 2 of K = 5 it failed (rel 0.18 after 245 its). Use the full Kc = K.
- **float32 LU:** failed (189 its, rel 3e-2) because the core is too ill-conditioned. Use float64 only.

**Pod cost at N72/Np73/K8:**
- core n = 90 520 real, 65.6 GB dense;
- LU of 4.9e14 flop, a few minutes if OpenBLAS sustains about 1.5 TF (measure it);
- peak memory about 80 GB including the 'harm' blocks;
- each apply streams the 66 GB factor once, likely 5–30 s in a memory-bound triangular solve;
- about 4–8 applies per Newton step, against 1807 now.

## 3. Harmonic decay — `decay.py ORBIT N K [Np]`

The script prints the following:
- max|ω̂_k| and max|ψ̂_k| per k, with a ratio column and a breakdown by radial band;
- geometric fits a_k ≈ Cρ^k over all k ≥ 1 and over the last half;
- the K at which the tail Cρ^{K+1}/(1−ρ) falls below 1e-12 and 1e-14;
- the same fit for the φ modes (reported as Np = 2M+1) and for the Chebyshev ξ modes (reported as N).

Points on the round-off plateau are excluded. **These fits are extrapolations.** Trust them only if the ratio column is roughly constant. With K = 8 there are 8 points, and ff2seed showed about 0.5 per harmonic, possibly down to its noise floor from k = 5.

On the sandbox's old N40 orbit the φ and ξ tails do not decay at all, which means it is under-resolved. That is the kind of warning the script is there to give.

## 4. Sizing the certified core

All figures assume Fix(S) (parity), are real, and use n = 2m₀ + 4Σ_{k≥1} m_k, with m_k = Nx·(M+1 or M) per field. Timings assume 1.5 TFLOP/s sustained; this is an assumption to measure on the pod.

**Jacobian nnz.** The per-harmonic blocks are already dense: products such as D_ξ·c·D_φ couple every (ξ, φ). The G rows are block-diagonal in k. The F rows couple all k, because the orbit carries every harmonic. So nnz ≳ n²/2. **Sparse LU gains nothing; the fill is dense.**

| N72, Np73 | n | dense f64 | LU flop (time) | ψ-eliminated* n / GB / LU time | no parity |
|---|---|---|---|---|---|
| K = 8 | 90 520 | 66 GB | 4.9e14 (6 min) | 45k / 16 GB / 1 min | 262 GB |
| K = 16 | 175 784 | 247 GB | 3.6e15 (40 min) | 88k / 62 GB / 5 min | 989 GB |
| K = 24 | 261 048 | 545 GB ✗ | 1.2e16 (2.2 h) | 131k / 136 GB / 16 min | 2.2 TB |
| K = 32 | 346 312 | 960 GB ✗ | 2.8e16 (5 h) | 173k / 240 GB / 40 min | 3.8 TB |
| K = 48 | 516 840 | 2.1 TB ✗ | 9.2e16 (17 h) | 258k / 534 GB ✗ | 8.5 TB |
| **K_GP = 287** | 3.06e6 | **75 TB ✗** | 1.9e19 (≈150 days) | 1.5e6 / 19 TB ✗ | 300 TB |

Np = 97, if decay.py asks for more angular modes, multiplies memory by 1.77 and LU cost by 2.35. Then K = 16 needs 437 GB, which is borderline.

\* ψ-elimination: G rows give ψ_k = L_k⁻¹(−E2 ω_k) per harmonic, with the wall/ring conditions handled by an influence matrix. The wake flux is rank one per k. This is an estimate and is **not implemented**.

### Certified (interval) inverse

- **Pure arb matrices are out of reach.** An arb_mat at n = 9e4 is 390 GB of arb_t, and a single-threaded arb matmul would take weeks.
- **The feasible route is floating-point BLAS plus a rigorous a-posteriori bound** (Rump / Ogita–Rump–Oishi midpoint-radius):
  - compute R ≈ J⁻¹ in float64;
  - bound ‖I − RJ‖ using |fl(AB) − AB| ≤ γ_n|A||B| (γ_n ≈ 1e-11 at n = 1e5), or with directed rounding;
  - the cost is about 4 dense n³ products and 3 n×n arrays.
  - K = 8: about 3e15 flop, roughly 1 h, 200 GB. Feasible.
  - K = 16: about 2e16 flop, roughly 4 h, 740 GB. **Does not fit** without ψ-elimination (190 GB) or out-of-core blocking.
- **The interval evaluation of J itself is cheap** next to the matmuls: build J at interval x̄, so the midpoint matrix plus a radius from γ-bounds on the assembly.

### Verdict

**A dense coupled core up to K_GP ≈ 287 is infeasible.** It exceeds the pod by 150× in memory (75 TB against 503 GB) and needs about 1e19 flop. Symmetry is already used, and ψ-elimination only brings it to 19 TB.

With ψ-elimination, the largest dense coupled core the pod can hold is about **K ≈ 32** (240 GB, certification with out-of-core blocking). Without it, the limit is K ≈ 16.

**What can work: exploit the block structure between K_c and K_GP.** Above the orbit's own band, the Jacobian is block-banded in k, with bandwidth equal to the orbit's significant harmonics. Its diagonal is B_k = L̄ − ikΩ.

1. **Dense coupled certified core** for k ≤ K_c (8–16).
2. **Middle band** K_c < k < K_GP:
   - certified per-harmonic block inverses. Each block is 2m ≈ 5.4k complex (0.5 GB). For all 287 blocks this is about 1e14 flop even with verification: hours.
   - a Neumann/Schur bound sup_k ‖B_k⁻¹‖·Σ_j‖A_j‖ < 1 for the coupling.
3. **Lemma GP tail** for k ≥ K_GP.

**The risk sits in step 2's contraction.** With time-mean blocks, ρ(I − JP⁻¹) = 1.97 at N20/K4 (spec_pc SGS note), so it fails at small k. It must improve like |ω̄′|/(kΩ).

**Next measurement (pod, cheap).** Estimate ρ_k = ‖B_k⁻¹ Σ_{j≠0} A_j‖ per k by power iteration, using 'harm2' parts, in the certificate's weighted norms. This gives the empirical crossover k*.
- If k* ≤ 16–32, choose K_c ≥ k* and the plan closes on the pod.
- If k* is larger, K_GP itself has to be lowered (sharper constants in Lemma GP), or the problem needs distributed memory (ScaLAPACK over several nodes).

Separately, the K that the orbit needs for its residual (from decay.py, likely about 12–20) is a different number from K_GP. Do not conflate the two.

## 5. Pod commands, in order

```
# 0. copy final_proof/scripts/{spec_pc2.py,finish_orbit.py,finish_orbit.sh,decay.py,symmetrise.py,spec_core_dealias.patch,test_pc2.py} to /workspace/fp/
# 1. let newton_ff2.py exit (it writes orbit65v5_FF2_N72_K8.npy); if killed instead, use the newest orbit65v5_FF2_N72_K8_it*.npy
pgrep -f newton_ff2.py || echo done
# 2. BLAS throughput check (sets expectations for the 66 GB LU)
python3 -c "import numpy as n,scipy.linalg as s,time;a=n.random.rand(20000,20000);t=time.time();s.lu_factor(a,overwrite_a=True);print('%.2f TF'%(2*2e4**3/3/(time.time()-t)/1e12))"
# 3. smoke test of harm2 against the PATCHED core, small size (< 1 min); expect harm2 ~4 its
cd /workspace/fp && mkdir -p pcore && cp /workspace/orbit65v5/{spec_core,spec_pc,spec_newton,omann}.py pcore/ && (cd pcore && patch -p0 < ../spec_core_dealias.patch) && SPEC_CORE_DIR=/workspace/fp/pcore python3 test_pc2.py 24 3
# 4. finish: patch (with backup) -> symmetrise -> Newton(harm2) -> decay
bash /workspace/fp/finish_orbit.sh /workspace/orbit65v5 orbit65v5_FF2_N72_K8.npy 72 8 harm2
```
