# 222. E_{e→c}: which test space, the resulting C_χ / Λ_S / exterior Lemma-P constants, and the exterior K-threshold resweep

Inputs: 105 (§1 cut + gauge v51, §2 Ŷ, Lemma 105-E table, v30 amendment), 154 §1.7 / I5 (Y_c = H⁻¹(D₂)), 203 §3–4, 209 §1 Step 4_w,
§2e, §4, 214 §3–4 + Referee 214. New script: `scripts/sweep222.py` (float evaluation of the closed-form bounds; 3 s).
Run: `OMP_NUM_THREADS=1 python3 sweep222.py 0.4355`. Orbit constants pol_k16 (209 caveat unchanged; production orbit POD).
Rings: core S₁ = [37, 50], exterior S₂ = [20, 24]; data radii ρ_a = 28.9, ρ_b = 34.7.

## 0. Verdict
| item | status |
|---|---|
| 1a. Test space of the E_{e→c} residual | **DECIDED (PROVED from the definitions): core test space** V(D₂) = {v ∈ H¹(D₂)², div v = 0, v\|_{r=1} = 0} (trace at R₂ free or 0 — both covered). The whole-plane dual never measures E_{e→c} |
| 1b. C_χ, Λ_S for E_{e→c} | **RIGOROUS (tail209 closed forms, v(1) = 0, v(R) free): C_χ ≤ 4.130, Λ_S ≤ 16.497** (ext ring). The fallback 9.062 / 24 is **not needed** |
| 1c. Exterior Lemma P constants | **CLOSED, reading-independent**: α = 10.28, β̂ = 5.72; layer mass by Lemma T (γ_tr = √2β̂ = 8.09). Referee-214 m ≠ 0 point: conflates two dualities (§1.3); in either Lemma-P reading A* = a₀, B* = β₀ (214 §3 ext rows) |
| 2. Exterior K threshold (resweep) | **x·y ≤ 2.5 for K ≥ 4.11·10⁵ (core W2) / 6.37·10⁵ (core W0); ≤ 2.0 for K ≥ 6.25·10⁵ / 9.75·10⁵.** 214's "×1.7" estimate was too pessimistic: actual shift ×1.05 (209: 3.9·10⁵ / 5.9·10⁵). Fallback constants would give 1.8·10⁶ / 2.9·10⁶. Label: closed-form bounds, float evaluation (IND), pol_k16 |
| E_{e→c} overall | **REDUCED** (unchanged list + one new flag, §1.4): exterior far-field sups (209 §2), frozen-field model of X's coefficient field, Π₂-leakage of the partitioned output (NEW, OPEN) |
| Items 9/11 | **OPEN** on 120 ≤ K < K* (unchanged) |

## 1. Which test space (item 1)

### 1.1 Where E_{e→c} lands
105 Lemma 105-E: E_ce y = [L, χ₂]^ψu₂ + p₂∇χ₂ + χ₂B_wu₂·1_{r<ρ_b}, u₂ = X(Π₂y), supported in S₂ ∪ [ρ₀, ρ_b] ⊂ D₂, "lands in Y_c".
Its size is ‖E_ce y‖_Ŷ = ‖Π₁E_ce y‖_{Y_c} + θ‖Π₂E_ce y‖_{Y_e} (105 v30). The block bound of 203/209 is the first term.

### 1.2 Y_c is the dual of the core test space
154 §1.7 (FORCED, I5): **Y_c = H⁻¹(D₂)**, ‖y‖²_Y = yᴴK_a⁻¹y with K_a the Stokes a-Gram **of the test space** — the core Galerkin
space (gal_basis: ψ = ψ_r = 0 at r = 1, all m; ψ₀(R₂) free = 0F, 214/105 v51). Its closure is V(D₂) above (trace at R₂: 0 with the
Dirichlet edge, the DtN trace with gal_bc — tail209's C_χ/Λ_S allow v(R) free, so both are covered). Hence, for any ring field z on S₂,
  ‖z‖_{Y_c} = sup_{v ∈ V(D₂)} ⟨z, v⟩/‖∇v‖_{L²(D₂)},
and for z = [Δ, χ₂]ψ (and the Ω∂_τ / advection commutators) the adjoint form gives
  ‖[Δ, χ₂]ψ‖_{Y_c} ≤ C_χ‖ψ‖_{S₂},  C_χ := sup_{v∈V(D₂)} ‖[Δ, χ₂]*v‖_{S₂}/‖∇v‖,  Λ_S := sup_{v∈V(D₂)} ‖v‖_{S₂}/‖∇v‖.
Every v ∈ V(D₂) has v(1) = 0, so the wall Poincaré |v(r)|² ≤ (log r/2π)‖∇v‖²_{r<r} is available: exactly tail209's hypothesis.
**⇒ C_χ ≤ 4.130, Λ_S ≤ 16.497 (RIGOROUS, 209 §2e).** Nothing in the parametrix ever pairs E_ce y against a whole-plane field: X's
norm Y_e only sees Π₂ of it (§1.4), and X itself is never applied to E_ce y (E is measured, not inverted, in Thm 105-NK).
The whole-plane fallback (9.062 / 24, Hardy ‖v/r‖ ≤ ‖∇v‖/|m|, m = 0 unpinned) would be the constant for a *different* norm, not a
valid-but-weaker alternative for this one. **Rejected as irrelevant.**

### 1.3 The two dualities (resolves Referee 214's m ≠ 0 remark)
Step 4_w uses two independent dual pairings:
| pairing | what it bounds | test space fixed by | constants |
|---|---|---|---|
| (R) residual side | ‖commutator(ψ)‖_{Y_c} ≤ C_χ‖·ψ‖_S | target norm Y_c (§1.2) | C_χ, Λ_S — **core** (v(1) = 0) |
| (P) Lemma P side | ‖ψ‖_S ≤ A*ε + B*‖u‖_layer | the norm of ε = ‖u₁‖₋₁ in Step 3, i.e. the Stokes inverse K used for X's output | a_m, β_m |
- For X (whole-plane), Step 3 is run with the whole-plane K, so (P) uses whole-plane test fields: m ≠ 0 needs no layer (a_m = 1,
  β_m = 0), m = 0 needs the r = 1 layer with gauge ψ₀(1) = 0 (214 §4). Layer mass: Lemma T (no wall Poincaré).
- If one instead ran Step 3 with a walled K (y_direct2's x-block variant), (P) uses walled test fields and m ≠ 0 needs pinning —
  214 §3 ext rows give a_m, β_m ratios ≤ 0.195 / 0.045 (m = 1) and ≤ 2.6e-32 (m ≥ 13), so still A* = a₀, B* = β₀.
- Referee 214's "m ≠ 0 still needs pinning if the core test space is used" applies to (P) only, and (P) is not fixed by Y_c.
  (R)'s test space being core does **not** force walled test fields in (P). Either way the Lemma-P constants are identical.
**Exterior Lemma P: α = 10.28, β̂ = 5.72 (arb, 214; δ ∈ (0, 0.1]); γ_tr = √2β̂ = 8.09; T1_ext = C_χ[Ωαδ₀^{−1/2}K^{−1/4}X +
Ωγ_trδ₀K^{1/4}√(TY)] (214 §4). CLOSED.**

### 1.4 Remaining caveats on E_{e→c} (not test-space issues)
- (i) **Π₂-leakage (NEW flag, OPEN).** Π₂z = ∇^⊥(χ̃₂ψ_z), with ψ_z the D-stream function of z, ψ_z(1) = 0. For z supported in [ρ₀, ρ_b],
  ψ_z is not 0 beyond it: m = 0 carries the net flux c = ψ_{z,0}(ρ_b) (giving c∇^⊥χ̃₂ on [ρ_a, ρ_b]), m ≠ 0 the harmonic tails. Hence
  θ‖Π₂E_ce y‖_{Y_e} ≠ 0 and ‖Π₁E_ce y‖_{Y_c} ≠ ‖E_ce y‖_{Y_c}. 203/209/this doc bound ‖E_ce y‖_{Y_c} only. Supports overlap
  (ring S₂ = [20, 24] < ρ_a = 28.9, but the B_w part reaches ρ_b), so this is the 182 partition constant c_χ question applied to the
  Lemma-203 bound; measured blocks avoid it (182 §7), the analytic bound does not. Needs: ‖Π₁z‖_{Y_c} + θ‖Π₂z‖_{Y_e} ≤ c‖z‖_{Y_c}.
- (ii) Coefficient field: g3_209 ext uses the orbit constants (U∞ 1.3895, g_f, Λ₁) on y_direct2's frozen field L_w; true X is Oseen
  about e₁ (U∞ = 1, g = 0, Λ = 0 ⇒ lighter), but the B_w part on [ρ₀, ρ_b] needs sup|Ū − e₁| there — 209 §2 far-field sups, REDUCED.
- (iii) 0F recompute of measured blocks (210): OPEN, unchanged.

## 2. Resweep (item 2) — sweep222.py
Changes vs g3_209: (a) certified 214 scale constants (core 26.05 / 13.56 / 14.50; ext 10.28 / 5.72), no pin203b; (b) ext T1 in the
Lemma-T trace form; (c) ext C_χ/Λ_S = 4.130 / 16.497 (decided) vs 9.062 / 24 (fallback, for comparison); δ₀ optimised on
[1e-7, 0.1] (600 pts; any δ₀ ≤ 0.1 is admissible, so the grid min is a valid bound). x·y := ‖E_c‖·‖E_{e→c}‖ (209 convention). Ω = 0.4355, W2 on ext.

| K | 120 | 240 | 960 | 7680 | 1.23e5 | 3e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|---|---|---|
| core ‖E_c‖ W2 | 71.19 | 32.03 | 11.58 | 4.315 | 1.769 | 1.382 | 1.003 | 0.555 |
| core ‖E_c‖ W0 | 75.11 | 35.01 | 13.40 | 5.270 | 2.221 | 1.741 | 1.268 | 0.703 |
| **ext ‖E_{e→c}‖ (decided)** | **107.6** | 48.28 | 17.60 | 6.648 | 2.742 | 2.144 | 1.557 | 0.862 |
| ext T1 / T2 / T3 | 102 / 0.4 / 5.4 | 46.8 / 0.19 / 1.3 | 17.4 / .07 / .15 | 6.62 / .02 / .01 | 2.74 / … | | | |
| ext (fallback 9.062/24) | 231.8 | 104.9 | 38.5 | 14.58 | 6.016 | 4.703 | 3.417 | 1.892 |
| **x·y (W2 × decided)** | 7658 | 1546 | 204 | 28.7 | 4.85 | 2.96 | **1.56** | 0.479 |
| x·y (W2 × fallback) | 1.65e4 | 3359 | 446 | 62.9 | 10.6 | 6.50 | 3.43 | 1.05 |

**Thresholds (bisection in K):**
| | x·y ≤ 2.5 | x·y ≤ 2.0 |
|---|---|---|
| decided, core W2 | **K ≥ 4.11·10⁵** | 6.25·10⁵ |
| decided, core W0 | **K ≥ 6.37·10⁵** | 9.75·10⁵ |
| fallback, W2 / W0 | 1.84·10⁶ / 2.90·10⁶ | 2.83·10⁶ / 4.49·10⁶ |
| 209 (wall-form ext, IND pins) | 3.9·10⁵ / 5.9·10⁵ | 6–9·10⁵ |

- **High-k range:** on [K*, 10⁹] (K* = 6.37·10⁵, W0, the conservative row) x·y is monotone decreasing (200-pt check) with max 2.5 at K*;
  beyond, every term is a fixed power K^{−1/4}…K^{−1} with positive coefficients once K ≥ 64, so x·y ~ K^{−1/2} → 0. Hence
  **sup_{K ≥ 6.37·10⁵} x·y ≤ 2.5; ≤ 1.56 at 10⁶ (W2), 0.48 at 10⁷.**
- T1 is ≥ 95 % of E_{e→c} at K = 120 and ≥ 99.8 % from K ≈ 7680; C_χ enters T1 linearly, which is why the fallback costs ×2.19 in E and
  ×4.5 in K. Λ_S only enters T3 (≤ 5 % at K = 120, negligible above 10³).
- 214's "×1.7 in K" guess over-counted: T1_ext grew ×1.11–1.14 on one factor only, and x·y ~ K^{−1/2} gives ≈ ×1.25; the certified
  core pins (α 26.05 vs sampled, γ 13.56) moved core W2 slightly down (71.6 → 71.2), net ×1.05.
- Status: bound formulas PROVED (203/209/214 structure), constants certified (arb) except orbit constants (pol_k16, 164 label) and the
  float evaluation of the root/min (IND; a rigorous rerun is script-sized: replace floats by arb and bracket the δ₀ min — not done).

## 3. Status summary
- Test space of E_{e→c}: **DECIDED — core V(D₂)** (Y_c = H⁻¹(D₂), 154 §1.7). C_χ = 4.130, Λ_S = 16.497: **RIGOROUS**. Fallback 9.062/24: not applicable.
- Exterior Lemma P (α 10.28, β̂ 5.72, γ_tr 8.09): **CLOSED**, independent of the (P)-side reading.
- Exterior threshold: x·y ≤ 2.5 for K ≥ 4.11·10⁵ (W2) / 6.37·10⁵ (W0) — **REDUCED** (float evaluation, pol_k16, Π₂-leakage, far-field sups).
- NEW OPEN: Π₂-leakage of the partitioned E_ce output (§1.4 (i)).
- Items 9/11: **OPEN** on 120 ≤ K < K* (unchanged; mid-band per 210).

## Referee 222/223/224 (hostile; 2026-09-30; one section, appended identically to 222, 223, 224)
Reruns: sweep222.py 0.4355 (3.4 s), cert_oseen_grad223.py 100 1.3635 / 200 1.4557 (6 s each), gal_dtn_k1.py --selftest (24 s, 1 thread),
gal_bc_k1patch.py --selftest (44 s). Independent check: scratchpad fd223.py (mpmath, 30 digits, finite differences of u_D).
| item | verdict |
|---|---|
| 222 1a test space = core V(D₂) | **AGREE.** Y_c = H⁻¹(D₂) is the dual of the core Galerkin test space (154 I5); a sup over the Galerkin subspace ≤ sup over V(D₂), and tail209's C_χ/Λ_S use only v(1) = 0 with v(R) free, so both edge variants are covered |
| 222 1b C_χ 4.130, Λ_S 16.497 | **AGREE** (209 §2e closed forms; same numbers in 209 l.26). Fallback 9.062/24 correctly irrelevant |
| 222 1c two dualities | **AGREE, with a caveat**: the argument is correct only if Step 3's ε is measured with X's own whole-plane Stokes inverse — that is a statement about the Step-3 write-up (214 §4), not proved in 222; either way A* = a₀, B* = β₀ per 214 ext rows, so the constants do not depend on it |
| 222 2 thresholds | **REPRODUCED** exactly: 4.110e5 / 6.370e5 (≤ 2.5), 6.251e5 / 9.752e5 (≤ 2.0); fallback 1.835e6 / 2.898e6. Label IND (float δ₀-grid min, root bisection) is right; the "monotone beyond 1e9" step is a hand argument (δ₀ is re-optimised per K, so "fixed powers" needs δ₀ fixed at its K* value — true since any δ₀ ≤ 0.1 is admissible; accept) |
| 222 Π₂-leakage flag | **AGREE it is real and OPEN**; it can only raise E_{e→c}, so the thresholds are conditional on c ≈ 1 |
| 223 Oseenlet gradient | **CONFIRMED.** Script rerun reproduces 3.966618 / 3.966566, S0 1.004340 / 1.002317. Closed-form r\|∇u_D\|_F agrees with mpmath FD of u_D to 10 digits at 5 points (incl. 3.93258 near the flank, x = 150), div u_D = 0 to 1e-37. Limit (a/π)√(π/2)e^{−½} = 3.9320 checked. NaN guard: `up()` asserts finite; sqrt(0) avoided by clamping w ∈ [0, 2], sig² ≥ 0 before sqrt — correct. DLMF 10.40 two/three-term enclosures p0, p1 have the right signs (ν = 0, 1; real z). Tail y ≥ 30: sig ≤ √(2y), sig·v³ ≤ v² — valid. B&B returns the max remaining upper bound at the box cap: valid. **CLOSED** (DLMF citation caveat as 215) |
| 223 mean-flow sups / POD list | AGREE (mean part harmless; k ≠ 0 exterior OPEN is the real gap; w_A and ∇w_A correctly REDUCED/OPEN). POD rows: plausible, not run |
| 224 §0 row A has no k ≠ 0 source | **CONFIRMED** (gal_bc.py l.20, l.227–240: source only under k == 0) |
| 224 §1–2 model | DEFINED as stated; one-way Riccati with smallest-Re branch, gap 27.9 plausible |
| 224 §3 selftest | **REPRODUCED** (default run = dx 0.5, Lx 120: T0 2.66e-7, wx 9.4e-3, dΛ 2.5e-2, S_rel(G) 1.8e-2/5.5e-3/1.0e-2). **Omission:** the second input (η²/2−1)G at Lx 120 gives S_rel 6.7e-2 and dS_rel 0.15 (m = 1, 2, 5) — not in the §3 table; and the "deficit shift of S" is 0.85–0.92 at Lx 60 but 0.28/0.43 at Lx 120. The shift is NOT converged in the domain length (×2–3), so "13–92 %" is a domain-dependent range, not a measurement. Downgrade §3 row A to **IND, unconverged (Lx)** |
| patch selftest | REPRODUCED: dense-vs-rows 2.45e-16 / 5.30e-16, unpatch 0; \|dA\|/\|A\| 6.8e-2 at M = 40 |
| 224 §4 C_res ≈ 0.21δ + 3.2e-3 | **REDUCED (IND), accept with one addition**: the profile error δ also enters the u_k·∇Ω̄ term (rate δ·‖M‖, ‖M‖(200) = 1.6e-2 from 221 vs kΩε = 6.8e-2), so ≈ 0.26δ, not 0.21δ. Term (c) keeps 213's c_r = 1 without citing 221, where the transport part (a) is the only ε/x residual — numerically consistent (221: 1.61e-3) |
| 221 vs 224 consistency | **CONSISTENT.** 221 C_res = 4.67e-2 is for Oseen + deficit convection WITHOUT u_k·∇Ω̄; 224's model includes it (221's third row, 1.6e-3 at exact profile). 224 at δ = 0: 3.2e-3 ≈ 221's 1.6e-3 + 224's closure term 1.3e-3. Both agree 213's 1.9e-3 was optimistic. 224 does not cite 221 — it should |
| k = 1 verdict | **BINDING stands** for everything implemented: production (uniform X, no row-A source) 0.0917; 224 with Oseenlet profile ≈ 0.032–0.04 (η₁ 1.4–10·Lip‖γ₁‖). Marginal only if the orbit's own mean profile is used (δ ≲ 1 %), not done |
| 224 §5 pod commands | **BUG:** no `GAL_R=200` exported; gal_core.RDOM defaults to 100 (gal_core l.312), so the Newton/checks runs would build the R = 100 mesh against the R = 200 checkpoint. Add `export GAL_R=200` (and the gal_R200_patch_v2 path check of 223 §3(a)). `--build` argv matches the parser; GAL_K1_D/KSET/ROWA are read |
