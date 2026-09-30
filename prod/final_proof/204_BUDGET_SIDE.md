# 204. Residual wall, budget side: direct inverse norm, the analytic Oseen outer row, and the Y₀ budget it gives

Parameters: Re = 65 on the diameter, ν = 2/65, R = 100 (Galerkin edge), X = ‖ζ‖ (k = 0: ‖r^{−a}ζ‖, a = ½), Y = Riesz norm of the Galerkin rows (140 §1); continuum data norm ‖PF‖ = L² mod gradients (185/186). NK constants as in 161: L = S_∞ = 5.56, Z = 0.5.
Scripts: `scripts/inv_norm_probe.py` (new; modes dense / ritz / step); scratchpad `uprime.py` (far-field |u′|, float).
Everything here is **IND** (float) unless marked otherwise.

## 0. Verdict
1. **The budget formula converts cleanly.** With A = DF(x̄)⁻¹ (or any A with ‖A‖ ≤ β, ‖I − A DF‖ ≤ Z), the NK/radii condition is
   **‖A F‖_X ≤ (1−Z)²/(2Lβ) = 0.0225/β.**
   - Route (b), bound Y₀ by β‖F‖: then ‖F‖_Y ≤ 0.0225/β².
   - Route (a), measure Y₀ = ‖AF‖_X directly, with γ := ‖AF‖_X/‖F‖_Y: then ‖F‖_Y ≤ 0.0225/(γβ).

   161/186 used β = G_max = C_core·σ. That gives 0.0225/(C_core·σ)² = **1.8e-10 (C = 470) … 1.3e-13 (C = 1.72e4)** at σ = 24. This reproduces the stated 1e-13 … 2e-10, so the chain is understood.
2. **What would make the current residual pass.** ‖PF‖ = 7.4e-3 … 3.8e-2 requires
   - route (b): **β ≤ 1.74 … 0.77**;
   - route (a): **γβ ≤ 3.0 … 0.59**.

   This is not plausible. The smallest direct Galerkin inverse norm measured so far, C_core, is ≥ 470 (140, a sub-block), and a DtN-closed near-Hopf operator has β ≫ 1. **The residual cannot pass by removing conservatism alone.**
3. **How the 9–12 order gap splits** (orders of magnitude, log₁₀):

   | component | size | status |
   |---|---|---|
   | σ² (gluing factor, if the direct β ≈ C_core) | **2.8** | removable by the direct β (item 1); must be MEASURED |
   | β/γ (route a instead of b) | 0 … ~3 (smoke, non-root: β/γ = 1.1e3) | removable; MEASURE on the orbit (pod) |
   | C_core² vs 0.0225/‖F‖ | 4.9 … 5.6 (C = 470), 8.0 … 8.7 (C = 1.72e4), minus route (a) gain | **real**: the residual must fall to ≈ 1e-7 … 5e-6 (C = 470) |

   Two further facts make things worse. The continuum ‖PF‖ is dominated by the angular tail |m| > 48 (186: 0.108 of the bracket). On that tail A is the tail inverse, whose gain is at most R/(ν(M+1)) = **66** at M = 48 (§3). So the tail part of Y₀ is about 66 × 0.1 ≈ 7 on the current orbit, against a requirement of ≈ 0.0225/β. **M must go up regardless of the budget side.**
4. **Smoke test of the probe** (prolonged pol_k8 → 6,6,4,1, N = 351, not a root):
   - dense β = 2.80e4 (next singular values 1.75e3, 220);
   - ritz lower bound climbing 44 → 4.3e3 in 6 iterations (inverse iteration, so slow);
   - step γ = 26 with GMRES true rel 4e-10.

   Code path CLOSED (IND). The numbers are not meaningful: this is not an orbit.
5. **Analytic Oseen outer row (§2): designed, not coded.**
   - The present rows are already the *linear* Oseen exterior: Oseenlet source ssrc·D in row A at k = 0, and multipoles through the exact Jacobi–Anger DtN in row B.
   - The missing linear piece is the exterior-vorticity contribution to row A.
   - The truncation error is then the exterior *nonlinearity*. Its size is |u′|/U ≈ F/√(4πνR) = **0.11 at R = 100**, measured as 0.06–0.23 on pol_k8 at r = 50–100. At Re = 65 and R = 100 it is **not** explicitly small.

   The correct plug is gluing to Theorem A at R₀ = 200 (195), not a better row.

## 1. Direct certified inverse bound — design and IND probe
**Operator.** J = DF_G(x̄), the full DtN-closed Galerkin Jacobian (`gal_jac.jac_action`). It includes the trace rows A/B and is bordered by (Ω, phase), in the packed Fix(S) layout.

**Norms.**
- X-norm: whitening c ↦ L_Xᴴc per (k,m), where GX comes from `trr_core.grams`. At k = 0 the weight is r^{−2a}; the Ω entry has weight wΩ.
- Y-norm: kept rows ↦ L_Y⁻¹R (GY Riesz). The k = 0 weight is r^{2a}. Trace rows get weight w_T in ℓ², and the phase row ℓ².
- Both maps are realified, because b is real.
- β := sup ‖J⁻¹b‖_X/‖b‖_Y.

| mode | what | output | cost |
|---|---|---|---|
| `dense` | columns of J (fork pool), real Grams, σ_max(L_xᵀ J⁻¹ L_y⁻ᵀ) | β exact (float) | O(N³). Memory ≈ 8·(8N)·N B for the whitening matrices ⇒ N ≲ 16k on the pod |
| `ritz` | Krylov space span{b₀, J⁻¹b₀, J⁻²b₀, …} with NB random starts; β_lb = σ_max over the space | **lower bound**, monotone in the iteration count | NB·NIT GMRES solves (Newton's OseenPC + recycled deflation) |
| `step` | γ = ‖J⁻¹r‖_X/‖r‖_Y for r = Galerkin rows (RHS_NPZ) or R(x̄) | the direct in-space Y₀ | one solve |

Why ritz is only a lower bound: without Jᵀ, inverse iteration converges to the eigen-direction of the smallest |λ|, not to the top singular vector. The smoke gap was 4.3e3 vs 2.8e4. An adjoint action would turn it into a true power method; see the upgrade path below.

**Certification path (REDUCED).**
- Build an interval enclosure of ‖A‖ and of Z = ‖I − A J‖ with A = the dense float inverse, only at N where `dense` fits.
- At production N use the Neumann/Schur split: Galerkin block ⊕ tail, with the analytic tail inverse (§3). The needed inputs are ‖I − AJ‖ on the block (arb matmul) and the off-diagonal coupling norms, which exist in 184/140 as ‖C‖, S_∞.

**POD commands** (orbit = converged radial test; run from `final_proof/scripts`, same env as Newton):
```
cd /root/cyl/prod/final_proof/scripts
export OMP_NUM_THREADS=32 GAL_RE=65 GAL_PC_MODE=oseen
# (i) direct in-space Y0 and gamma on the real orbit (1 solve)
PROBE_MODE=step python3 inv_norm_probe.py /workspace/radtest_16_14_48_8.npz 16,14,48,8 /workspace/inv_step_16_14_48_8.json
# (ii) Ritz lower bound on beta (NB*NIT = 60 solves)
PROBE_MODE=ritz PROBE_NB=4 PROBE_NIT=15 PROBE_RTOL=1e-10 \
  python3 inv_norm_probe.py /workspace/radtest_16_14_48_8.npz 16,14,48,8 /workspace/inv_ritz_16_14_48_8.json
# (iii) exact beta vs ritz at a dense-feasible size (validation only: the K=2 truncation is NOT an orbit)
GAL_PC=none OMP_NUM_THREADS=4 PROBE_WORKERS=30 PROBE_MODE=dense \
  python3 inv_norm_probe.py /workspace/radtest_16_14_48_8.npz 16,14,16,2 /workspace/inv_dense_16_14_16_2.json
```
Sizes: N = 159 033 (16,14,48,8), 15 827 (16,14,16,2).
Also run (i) with RHS_NPZ = the Galerkin rows of the continuum F from strongres3 at a larger (K, M). That is the in-space part of the true Y₀.

**Upgrade path (not done).** Add `jac_adjoint_action` by transposing `gal_jac.block` (it already assembles the (k,k′) blocks, as used in trr_core.coupled_mode). Then `ritz` becomes Golub–Kahan–Lanczos on L_xᵀJ⁻¹L_y⁻ᵀ, which gives a converged σ_max rather than a lower bound.

## 2. Analytic Oseen far-field row at R — statement, error, plug-in
**Present rows** (`gal_bc.boundary_rows`, per k and m; T = ψ-traces):
- Row A (ψ-trace dof, m ≠ 0): R ψ_r + |m|ψ − δ_{k0}(2R ŝin + R·ssrc·D) = 0. This is the harmonic exterior plus the k = 0 Oseenlet wake source.
- Row B (ψ_r-trace dof, all m): R(ω_r − X_k(Ω) ω) = 0. Here X_k is the exact Jacobi–Anger Oseen DtN (exact for M ≥ 350; the ring symbol otherwise).

**Proposed exact-linear row.** Exterior field = Oseenlet (strength D) + decaying Oseen multipoles e^{λx}K_n(μ_k r)e^{inθ}, where μ_k² = λ² + ikΩ/ν and λ = 1/(2ν).
- Row B unchanged; it is already this.
- Row A must add the ψ induced by the exterior vorticity at every k. Replace it with
  **R ψ_r + |m|ψ − R·(S_k ω)_m − δ_{k0}(2R ŝin) = 0,**
  where S_k = trace map (ω-trace ↦ induced ψ-flux) built on the same factor (L, U_r) as X_k:
  - Take the exterior ω = Σ_n c_n e^{λx}K_n(μ_k r)e^{inθ}, with c = U_r-coordinates of the ω-trace.
  - Solve Δψ = −ω in r > R with the harmonic decay condition.
  - Obtain the m-coefficients of R ψ_r + |m|ψ at R by the Poisson–Laplace exterior Green identity: (R∂_r + |m|)ψ_m(R) = ∫_R^∞ (R/s)^{|m|} ω_m(s) s ds (m ≠ 0; from (r^{−|m|}(rψ′+|m|ψ))′ = −r^{1−|m|}ω). This is a 1-D radial quadrature per (n,m), cached like `_ExactBasis`.
  - The present k = 0 term ssrc·D is exactly this map applied to the Oseenlet alone, so S_0 generalises it.
- Cost: one (2M+1)×r matrix per k, Ω-dependence through μ_k only, the same as X_k. It plugs into `Closure.rows` as `A -= R*(om @ Ur) @ S_k(Omega).T`. The Jacobian goes through `dense_blocks`, which handles it automatically since the term is linear in the traces. d/dΩ is analytic, as for X_k.
- Size: ~150 lines in gal_bc plus a test. **Not coded here.**

**Truncation error (what remains after the exact-linear row).** Let N_k = Σ_{k′} (u′_{k−k′}·∇ω′_{k′}) for r > R. The row residual is
  ε_k(R) = R‖(∂_r − X_k)ω^{NL}_k(R)‖ + R‖S_k‖·‖ω^{NL}_k(R)‖, with ω^{NL}_k = O_k⁻¹ 1_{r>R} N_k.
Relative to the linear exterior, ε ≈ sup_{r ≥ R}|u′|/U:
- k = 0 (Oseen wake deficit, F = C_d/2): **ε₀(R) ≈ F/√(4πνR) = 0.11 (R = 100), 0.078 (R = 200)**, decaying only like R^{−½}. The measured mean-perturbation max on pol_k8 is 0.155 at r = 100.
- k ≠ 0 (street): linear Oseen decay along the wake is e^{−(Re μ_k − λ)r}. At k = 1, Re μ₁ − λ = (kΩ/ν)²/(8λ³) = 3.6e-3, so e^{−0.36} at R = 100: essentially no decay. The measured max|u_osc| is 0.23 (r = 50), 0.16 (r = 80), 0.06 (r = 99.9); the drop right at the edge is a closure artefact.

⇒ **The truncation error is O(10⁻¹) relative, not O(10⁻¹⁰).** No R reachable by the Galerkin makes it explicit-small with a linear row, because of the R^{−½} law at k = 0. A second-order Oseen (Kerr–Babenko) wake term would gain one factor ε₀, to ≈ 1e-2. **The row is therefore not the route to the budget.** The exterior r > R must be carried by the far-wake Theorem A (195, R₀ = 200) as an unknown with its own contraction; the row stays a numerical closure.

## 3. Formula: measured inverse norm → new Y₀ budget
Split F = P_G F + (I−P_G)F, with A = J⁻¹ ⊕ Λ_t⁻¹ (Λ_t = tail operator for |m| > M or |k| > K).
- **Y₀ = ‖J⁻¹P_G F‖_X + ‖Λ_t⁻¹(I−P_G)F‖_X ≤ γ_G‖P_G F‖_Y + g_t‖(I−P_G)F‖_Y**, with g_t ≤ R/(ν(M+1)) (angular Poincaré ‖u‖ ≤ (r/|m|)‖∇u‖, plus viscous coercivity; convection is skew). At M = 48, g_t ≈ 66.
- β = max(‖J⁻¹‖, g_t) + coupling. Z = ‖I − A DF‖ ≤ g_t·‖(ū·∇ + ·∇ū) tail coupling‖ + block part.
- **Pass condition: Y₀ ≤ (1−Z)²/(2Lβ) = 0.0225/β** (Z = 0.5, L = 5.56).

With the current numbers (tail ‖(I−P)F‖ ≈ 0.108, in-space ≤ 0.09, from 186):

| β (direct) | Y₀ allowed | tail part g_t·0.108 | in-space ‖P_GF‖ allowed (γ = 30) |
|---|---|---|---|
| 470 | 4.8e-5 | 7.1 | 1.6e-6 |
| 3000 | 7.5e-6 | 7.1 | 2.5e-7 |
| 1.72e4 | 1.3e-6 | 7.1 | 4.4e-8 |

The tail needs ‖(I−P)F‖ ≤ 0.0225/(β·g_t) ⇒ 7e-7 (β = 470) … 2e-8 (β = 1.72e4) at M = 48. The Gaussian angular tail (161) makes that about M ≈ 150–250, not 300.

**Number that would make the current residual pass: β ≤ 0.77–1.74 (route b) or γβ ≤ 0.59–3.0 (route a). Out of reach.** The realistic gain from the direct route is the σ² = ×576 plus route (a)'s β/γ, i.e. 3 to 6 of the 9–12 orders. The allowance rises from 1e-13…2e-10 to about 4e-8…2e-6 (β = 1.72e4…470, γ ~ 30, IND and to be measured).

## 4. Status
| item | status |
|---|---|
| Budget ⇔ inverse-norm formula (0.0225/β, route a/b) | **CLOSED (algebra)**; reproduces 161/186's 1e-13…2e-10 |
| inv_norm_probe.py (dense/ritz/step) | **CLOSED (IND)**, smoke at N = 351: dense β 2.8e4, ritz lb 4.3e3, γ 26 (non-root, numbers not meaningful) |
| β, γ on radtest 16,14,48,8 | **OPEN — POD** (commands in §1) |
| certified ‖A‖, Z | **REDUCED**: interval ‖I−AJ‖ at dense N plus the Schur tail split; adjoint action needed for converged σ_max at production N |
| analytic Oseen row | **REDUCED (design)**: S_k row-A correction specified. Truncation error ε ≈ F/√(4πνR) = 0.11 at R = 100 ⇒ not a budget route |
| gap attribution | **REDUCED (IND)**: ≤ 3–6 of the 9–12 orders are conservatism; the rest (≥ 5 orders; tail ×66 at M = 48) is real residual |

## Referee 204
| item | verdict | notes |
|---|---|---|
| 0.0225/β | ACCEPTED | discriminant of Y − (1−Z)r + (Lβ/2)r²: (1−Z)²/(2Lβ) = 0.25/11.12 = 0.02248 |
| route b reproduction | ACCEPTED | β = 470·24 ⇒ 1.77e-10; 1.72e4·24 ⇒ 1.32e-13 ✓ |
| pass thresholds | ACCEPTED | √(0.0225/‖F‖) = 1.74/0.77; 0.0225/‖F‖ = 3.0/0.59 ✓ |
| σ² = ×576 (2.8 orders) | ACCEPTED_WITH_NOTES | valid only if the direct β ≈ C_core; that is unmeasured |
| real gap 4.9–8.7 | ACCEPTED_WITH_NOTES | arithmetic ✓ but this is the route-(b) C² count. With route (a) and the speculative γ ≈ 30 it is γC·‖F‖/0.0225 ⇒ 3.7–5.9 orders; §4's "≥ 5 orders real" should read "≈ 4–9 depending on route/C". γ = 30 is a guess (smoke γ = 26 was on a non-root) |
| g_t = R/(ν(M+1)) = 66 | ACCEPTED_WITH_NOTES | correct if Y is H⁻¹-dual (ν‖∇ζ‖² ≤ ‖f‖₋₁‖∇ζ‖). If the GY Riesz norm is L²-type the coercive bound is R²/(ν(M+1)²) = 135. Also ignores the r^{∓a} k=0 weights. Verify which dual norm GY realizes |
| "rows already linear Oseen + multipoles" | ACCEPTED_WITH_NOTES | overstated as a headline: gal_bc row A is harmonic + k=0 Oseenlet (ssrc·D) only; row B is the exact Oseen DtN. Doc's own next bullet admits the missing exterior-vorticity term in row A — so "partially linear Oseen" |
| exterior NL floor F/√(4πνR) | ACCEPTED_WITH_NOTES | 0.1096 (R=100), 0.0775 (R=200) ✓; heuristic (order-of-magnitude, not a bound). **Arithmetic slip:** Re μ₁ − λ = (Ω/ν)²/(8λ³) = 5.86e-3 (checked also exactly), not 3.6e-3; decay e^{−0.59} at R=100. Conclusion unchanged |
| conclusion (glue to Theorem A) | ACCEPTED | |
| probe script | ACCEPTED_WITH_NOTES | ritz is correctly labelled a lower bound: T = W_X J⁻¹ restricted to span of whitened b's, σ_max over a subspace ≤ true σ_max (Rayleigh–Ritz of a restriction); QR/pinv step correct. dense: β = σ_max(L_xᵀJ⁻¹L_y⁻ᵀ) with Gram Choleskys — correct realified. step: γ uses float GMRES (true_rel reported) — IND only. dense uses np.linalg.inv, fine at N ≤ 6000 |
**Final: budget algebra CLOSED; probe CLOSED (IND); β, γ OPEN — POD; certified ‖A‖, Z REDUCED; Oseen row REDUCED (design); gap attribution REDUCED (IND), real part ≈ 4–9 orders by route.**
