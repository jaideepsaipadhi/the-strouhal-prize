# 126 — Edge reflection ρ_R (117-R), the k = 0 defect amplification, and the choice of R₂ (round v22/v23)

Owner: this file and `scripts/er_*.py` with their logs. **02 and every other file untouched.** Labels: PROVED / IND (float, indicative) / OPEN.
Inputs: 117 (Lemma 117-T/R, `k0n_cancel.py`), 112 (layout), 115 (base-flow factors), 121 (c_A, cost), REFEREE "113–122", `gal/gal_bc.py` (exact DtN at r = 100).

| script | log | what | run |
|---|---|---|---|
| `er_box.py` | `er_box_h04.log`, `_h04_k124.log`, `_h06_k0.log`, `_h02_k16.log` | **direct** solve of the reflection d (homogeneous Oseen, Dirichlet d = −u^T on the edge) for exact outgoing Oseen fields; ρ_R in H¹(S₁) | 5–70 s per (k, R_e) |
| `er_amp.py` | `er_amp.log`, `er_amp_nozero.log`, `er_amp_box.log` | decomposes 117's "δ = 1e-3 → 4.3" into relative ring defect × gain | < 3 min |
| `er_rowA.py` | `er_rowA.log` | is gal_bc's r = R closure (rows A + B) transparent? | < 10 s |
| `er_budget.py` | `er_budget.log` | fitted laws, production extrapolation, required R_e/ρ_c | < 1 s |

## 0. Verdict

1. **Reflection law (IND, direct computation).** With a Dirichlet core edge at R_e and core ring S₁ = [ρ_c′, ρ_c], the reflection has two mechanisms, and nothing else matters.
   - **Potential dipole, every k:** ρ_R ≈ 0.6–0.8 (ρ_c/R_e)^{2} (fitted p = 1.7–2.2).
   - **Drag/flux mode, k = 0 only:** ρ_R ≈ 0.30 (ρ_c/R_e)^{1.03}. **First order.** Mechanism: the Oseen drag field carries flux +Q in the source and −Q in the wake. A Dirichlet edge sees the wake-flux deficit as an m = 1 Neumann datum, and that produces a *uniform* interior stream of size ~Q/(πR_e).
   - Vortical wake families: ≤ 1.4e-2 at R_e/ρ_c = 1.67, decaying like (ρ_c/R_e)^{2.4–5}. At k = 16 they are ≤ 1e-5.
   - So 117's "(ρ_c/R_e)², one mode" was right for k ≥ 1 and **wrong at k = 0**, where the law is one power slower.
2. **Where "δ = 1e-3 → 4.3" comes from.** It is **not** a 4000× amplification.
   - In `k0n_cancel` the defect is an absolute reaction δ against the k = 0 symbol floor λ = 1e-3. So δ = 1e-3 is a **44 % relative defect on S₁** (ε_y = 0.44).
   - The loop gain per unit relative ring defect is G₀ ≈ 9 in the 80-box. It falls to 6.2 and then 3.7 as the box doubles, which is periodic wake wrap-around. It is not the torus K = 0 mode, since removing that mode changes nothing.
   - Measured gains G_k: k = 0: 3.7 (still falling with box size), k = 1: 1.2, k = 4: 1.4e-3.
   - **Fix: book every defect as a relative ring defect ε := ‖(C − C^T)y‖_{S₁}/‖C^T y‖_{S₁}, and set Π_k ≈ G_k(ρ_R + ε).** At k = 0 (λ = 0) an absolute δ has no meaning.
3. **The fix is an exact-DtN edge, and it only half exists.**
   - Row B (ω, Jacobi–Anger) is exact to 1e-12–3e-10, and row A (the ψ Laplace DtN plus the drag source) is exact on the dipole and drag modes. **These are precisely the two mechanisms in item 1, so the core edge at r = 100 with gal_bc's closure removes the dominant reflection.**
   - Row A is **not** exact on the vortical wake families. Its relative residual is 0.70–0.96 for R = 20–200 (`er_rowA.log`).
   - The leftover reflection is bounded, IND, by the Dirichlet wake-family values: ≈ 8e-3 (k = 0) and 7e-3 (k = 1) at R_e/ρ_c = 2.
4. **Choice: R₂ = 100 with the exact-DtN edge, ρ_c = 50 (R₁ = 20).** This is the existing L80f core, so the ×3–12 cost of 121 disappears.
   - Budget: Π₀ ≈ 3.7·(8e-3 + ε) and Π₁ ≈ 1.2·κ₁·(7e-3 + ε), with κ₁ ≤ 18 (115's base-flow factor), so Π₁ ≲ 0.15 + 22ε.
   - That requires **ε ≤ 1e-2 (k = 0) and ε ≤ 1e-3 (k = 1)**.
   - Fallback if the DtN edge cannot be certified: a Dirichlet edge at **R_e ≥ 10.4ρ_c** (k = 0, drag mode). With ρ_c = 90 this is R₂ ≈ 1e3, not 10⁴.

## 1. Direct reflection computation (`er_box.py`) [IND]

**Setup.**
- d solves (λ + ∂₁ − νΔ)d + ∇π = 0 and div d = 0 in the core square [−R_e, R_e]², with d = −u^T on the edge. ν = 2/65 and λ = ikΩ.
- u^T is an **exact** outgoing Oseen field in closed form:
  - dip = ∇(x/r²);
  - W0: ψ = θ;
  - W1: ψ = ∂₁θ, with θ = e^{Kx}K₀(κr), K = 1/2ν, κ² = K² + λ/ν;
  - drag = Lamb's Oseenlet ∇ln r/2K + ∇θ/2K − θe₁ (k = 0).
- The edge ψ comes from the perimeter flux integral. Closure is ≤ 9e-5 at k = 0 and ~1e-15 otherwise.
- Discretisation: ψ–ω finite differences on a tensor grid clustered to ν/2 at the edge, a cubic Thom wall-vorticity condition, and a banded direct LU.
- Ring: S₁ = [8.39, 12], which is 112's equal layout scaled to R₁ = 2, ρ_c = 12. ρ_R = ‖d‖_{H¹(S₁)}/‖u^T‖_{H¹(S₁)}.
- **Checks.** h₀ = 0.4 → 0.25 moves ρ_R by < 1.5 % at k = 0. Central vs upwind ∂₁ differs by < 7 % at k = 1. At R_e = 28, h₀ = 0.6 and h₀ = 0.4 agree to 3 digits.

**ρ_R at gap = R_e − ρ_c** (full table in the logs):

| k | family | 1 | 2 | 4 | 8 | 16 | 28 | fit a(ρ_c/R_e)^p |
|---|---|---|---|---|---|---|---|---|
| 0 | dip | 0.52 | 0.47 | 0.39 | 0.29 | 0.17 | 0.094 | 0.74, p = 1.72 |
| 0 | **drag** | 0.43 | 0.33 | 0.25 | 0.19 | 0.13 | **0.087** | **0.30, p = 1.03** |
| 0 | W0 | 0.16 | 0.072 | 0.033 | 0.014 | 5.4e-3 | 2.5e-3 | 0.042, p = 2.4 |
| 1 | dip | 0.63 | 0.53 | 0.40 | 0.26 | 0.13 | — | 0.77, p = 2.1 |
| 1 | W0/W1 | 0.14 | 0.064 | 0.029 | 0.012 | 4.8e-3 | — | 0.045, p = 2.7 |
| 2 | dip | 0.63 | 0.53 | 0.40 | 0.25 | 0.12 | — | 0.79, p = 2.2 |
| 4 | dip | 0.57 | 0.47 | 0.34 | 0.21 | 0.11 | — | 0.61, p = 2.1 |
| 4 | W0 | 0.044 | 0.019 | 7e-3 | 2.1e-3 | 3.8e-4 | — | p = 5 |
| 16 | dip / W0 | 0.51 / 7e-5 | 0.44 / 1e-5 | 0.33 / 3e-7 | — | — | — | 0.60, p = 2.1 |

**How ρ_R decays with the gap.** It is **algebraic in R_e/ρ_c, not in the gap**, because the dominant mechanisms are potential and flux data, which are scale-free. There is no e^{−gap/2ν} protection except for the vortical families on the outflow side. The wake families decay faster as k grows, because their trace is damped by e^{−νk²Ω²x}.

## 2. The defect amplification (`er_amp.py`) [IND]

The table reports ε_y = relative ring defect on S₁ and G = (XY/y)/ε_y:

| case | δ/λ | ε_y | XY/y | G |
|---|---|---|---|---|
| k = 0, λ = 1e-1 | 1e-2 | 1.4e-2 | 4.5e-4 | 0.033 |
| k = 0, λ = 1e-2 | 0.1 | 0.072 | 0.16 | 2.2 |
| k = 0, λ = 1e-3, δ = 1e-3 (117's "4.3") | **1** | **0.44** | 4.1 | 9.4 |
| k = 1 | 2e-3 | 0.019 | 0.024 | 1.2 |
| k = 4 | 6e-4 | 0.016 | 1.5e-5 | 9e-4 |

- **G is linear in ε.** It is flat in δ to within 10 %.
- **G₀ grows as λ → 0 because the wake is long.** With the box at fixed h, G₀(λ = 1e-3) is 8.9, 6.2 and 3.7 for Lb = 40, 80, 160. Part of this is periodic wake wrap, and part is the global δu acting along the whole wake.
- **The torus zero mode is not the cause.** Removing K = 0 leaves G unchanged (`er_amp_nozero.log`).
- **Weighted k = 0 norm.** It changes only how ε is measured, not G. The ring norm is what enters 117-R. The needed statement is a ring-relative bound on the certified C, e.g. from certinv2 with `--rhs` on the edge trace.

## 3. Could the core edge BE the exact DtN? (`er_rowA.py`) [IND + PROVED form]

**Form (PROVED, from 117-R by linearity).** If the edge operator B satisfies B u^T = β(u^T) for every exact outgoing field, then d solves the homogeneous core problem with edge data −β. So ρ_R ≤ ‖core Dirichlet-to-ring map‖·‖β‖.

What gal_bc's r = 100 closure gives for β:
- **Row B:** ≤ 3e-10, from gal_bc's own measurement on exact exterior vorticity.
- **Row A:** zero on the dipole (harmonic, decaying) and on the drag mode (the ssrc·D term), which are exactly the two dominant mechanisms of §1.
- **Row A on vortical wake families:** relative residual 0.70–0.96. Row A imposes a harmonic exterior ψ, but wake vorticity outside R changes ψ through Biot–Savart. Those families reflect only 5e-3–1e-2 under Dirichlet at R_e/ρ_c = 2 (§1), and that is the IND bound used for them.
- **Cost:** the edge becomes the dense interface block already present in the pipeline, which is certinv2's m = 1 or border path (117 §0.5).

Transparency still needs (T1). The operator outside r = 100 is not Oseen-e₁: the Ū − e₁ wake remnant and x̄'s harmonic coupling remain. **That remnant moves to the exterior diagonal**, as 110's K and 113's ‖K^m‖. It is not a loop term. This is 117 §3's alternative, now with R_T = R_e = 100.

## 4. Choice of R₂ and the budget

**DECISION: R₂ = R_e = 100, core edge = gal_bc rows A + B (exact DtN), ring S₁ = [ρ_c′, ρ_c] = [≈37, 50], R₁ = 20.** This replaces 121's (20, 10⁴) and its Dirichlet edge. Reasons:
- The DtN edge removes both dominant reflections, and the leftover is ~1e-2.
- The same loop bound with a Dirichlet edge needs R_e ≥ 10.4ρ_c. That is forced by k = 0 drag, which decays only like 1/R_e, so ≈ 1e3 once ρ_c ≥ 90.
- The layout cost is the existing L80f (n = 3.64e5 per harmonic), instead of ×3–12 on k ≤ 2.
- c_A stays at 5.26 (121 §2, R = 100), instead of 222.

**Budget (IND): Π_k ≈ G_k·κ_k·(ρ_R + ε_k), target ≤ 0.1.**

| k | G_k | κ_k (115) | ρ_R, DtN edge | allowed ε_k | ρ_R if Dirichlet at R_e = 100 |
|---|---|---|---|---|---|
| 0 | 3.7 | ? (not measured) | ≤ 8e-3 | ≤ 1e-2 (for κ₀ = 1) | 0.19 (Π 0.7, fails) |
| 1 | 1.2 | ≤ 18 | ≤ 7e-3 | ≤ 1e-3 (the ρ_R share already costs 0.15) | 0.19 (Π 4, fails) |
| 2 | ~0.5 (interp.) | 6.6 | ≤ 5e-3 | ≤ 2e-2 | 0.2 |
| ≥ 4 | ≤ 1.4e-3 | ≤ 4.5 | ≤ 1e-3 | not binding | not binding |

**k = 1 is marginal even with the DtN edge,** because of κ₁. It closes only if:
- the bordered k ∈ {0, 1, 2} core inverse reduces κ₁ (REFEREE decisive item 2), or
- row A is corrected for exterior vorticity. That correction is a Biot–Savart term of the known exterior Oseen vorticity, and it is linear in the row-B unknowns. It would make ρ_R ~ 1e-10.

## 5. Status table

| item | status | evidence |
|---|---|---|
| (1) Dirichlet-edge ρ_R per k vs R_e (k = 0, 1, 2, 4, 16) | **COMPUTED (IND)**, direct solve with exact u^T: dip ∝ (ρ_c/R_e)², drag (k = 0) ∝ ρ_c/R_e | §1, er_box_*.log |
| Decay with the gap | **REDUCED**: algebraic in R_e/ρ_c (scale-free potential/flux); exponential only for wake families | §1 |
| (2) Origin of "1e-3 → 4.3" | **CLOSED (explained, IND)**: 44 % relative ring defect × gain 9.4. The gain is box-size dependent (wrap), 3.7 at Lb = 160 | §2, er_amp*.log |
| Defect bookkeeping fix | **CLOSED (form)**: Π ≤ G·κ·(ρ_R + ε), ε ring-relative | §2 |
| Exact-DtN edge transparency | **REDUCED**: row B exact (3e-10); row A exact on dip + drag, **not** on wake families (residual 0.7–0.96) → ρ_R ≲ 1e-2 (IND) | §3, er_rowA.log |
| (3) R₂ choice | **DECISION**: R₂ = 100, DtN edge, ρ_c = 50; Dirichlet fallback R_e ≥ 10.4ρ_c (≈ 1e3) | §4, er_budget.log |
| Certified ρ_R and ε | **OPEN**: certinv2 `--rhs` with edge data β (row-A wake residual) and the Z₁ residual pushed to S₁ | — |
| k = 1 closure (κ₁ = 18) | **OPEN**: needs the bordered-core κ₁ or the row-A Biot–Savart correction | §4 |

## 6. Self-referee

- **SR1 (proxy operator).** Everything uses constant-coefficient Oseen-e₁, with no cylinder and no Ū.
  - This is the right operator for the *edge*, since r ≥ ρ_c′ is the far field.
  - Near-core effects enter only through κ_k (115), which is multiplicative and was booked as such. κ₀ is unmeasured.
- **SR2 (geometry).**
  - The edge is a square and S₁ is circular. For a circle the dipole coefficient changes by O(1), but the exponent does not.
  - Extrapolating from ρ_c = 12 to production ρ_c = 50–90 assumes scale-freeness. That holds for the dipole and flux mechanisms. The wake families depend on ν and on scale, and their extrapolation is the weakest number here (8e-3).
- **SR3 (gains G_k).** They come from the periodic 117 geometry, with ring R₂ = 24 and a global δ.
  - G₀ had not converged in box size (3.7 and still falling), so it may be conservative.
  - G₂ and G₁₆ are interpolated, not measured.
  - The norm is L²(y) → L²(XY), not the 12/83 NK norm.
- **SR4 (row-A test).** It checks the rows against *pure* wake families. In the pipeline, row A and row B act together, and the reflection β_A → d → S₁ was not solved for a circular DtN edge. The 8e-3 is a Dirichlet-level proxy for it, not a computation.
  - The next cheap step is a polar solver with rows A + B on the edge, reusing gal_bc at small M. It is not done.
- **SR5 (not done / discarded).** A Brinkman-penalised FFT version did not converge within budget (GMRES) and was deleted. The drag-mode first-order law was checked only up to R_e/ρ_c = 3.3 (p = 1.03 on 28 → 40), which is consistent with the flux argument.
- **SR6 (consistency with 121).** 121's R₂ = 10⁴ rationale was void (REFEREE). This doc's fallback R₂ ≈ 1e3 would fix k = 0 via drag and has nothing to do with 112's majorants.
- **Reproduce.**
  - `python3 er_box.py 0.4` (≈ 4 min; add `ER_KS=`, `ER_RES=` to select).
  - `python3 er_amp.py 256 [nozero|box]`.
  - `python3 er_rowA.py`.
  - `python3 er_budget.py`.
