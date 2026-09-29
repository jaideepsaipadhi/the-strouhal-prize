# 135 — Dirichlet-edge fallback: full loop budget at R_e ∈ {300, 1000, 3000} with the real orbit's base-flow factor (round v27, item 2)

Owner: this file and `scripts/db_*.py` with their logs/json. **02 and every other file untouched.** Labels: PROVED / IND (float, indicative) / OPEN.
Inputs: 126 (Dirichlet reflection laws, gains G_k, relative-ε bookkeeping Π_k ≤ G_k κ_k (ρ_R + ε_k)), 115 (lr_near discretisation, steady-proxy κ₁ = 17.8), 117 (Lemma 117-R), REFEREE "124/126/127" (keep the Dirichlet R_e ≥ 10.4ρ_c fallback costed; κ₀ unmeasured).

| script | log / output | what | run |
|---|---|---|---|
| `db_meanflow.py` | `db_orbit_R40_h*_N*.npz` | samples **pol_k16** (16,10,48,16, \|R\| = 4.8e-11) on the lr_near log-polar grid: time-mean ψ̄, ω̄ (base lift included, exact basis derivatives) and the k = 1 harmonic ψ₁, ω₁; Ω = 0.441435 | 2 s |
| `db_near.py` | `db_near_R40_coarse.log`, `db_near_R40_h0.06_N96_k1_0_2.json` | κ_k = ‖C_mean‖/‖C_prox‖ per harmonic (same norms as lr_near); **k = 1 also Ω-bordered**: [[S, b],[cᴴ, 0]], b = ∂_Ω(residual)₁ = i e^{2x}ω₁, c = ψ₁ | 5–10 min/k (starved node) |
| `db_budget.py` | `db_budget.log`, `db_budget.json` | Π_k, allowed ε_k, two-level layout cost | < 1 s |

## 0. Verdict

1. **The real orbit's base-flow factor at k = 1 (mean flow of pol_k16, R_D = 40, coarse grid 0.06/96), IND:**

   | k | κ_k (real mean flow) | 115 steady proxy, same coarse grid / fine | nearest eigenvalue of L(ū) − dist to ikΩ |
   |---|---|---|---|
   | 0 | **1.07** (first measurement of κ₀) | — | −0.030 ± 0.002i, 0.030 |
   | 1, raw | **14.2** | 4.96 / 17.8 | **−0.0073 + 0.4376i, dist 0.0083** |
   | 1, **Ω-bordered** | **2.59** | — | (time-translation direction removed) |
   | 2 | 0.985 | — / 1.02 | −0.157 + 0.811i, 0.17 |

   - The mean flow is **more** resonant than the steady proxy: the eigenvalue sits 0.008 from iΩ (the 115 R1 / mean-flow-marginality prediction, now measured). Raw κ₁ is therefore ≈ the proxy's (14 vs 18), not better.
   - **The border removes it.** With the Ω column and phase row built from the orbit's own k = 1 harmonic, κ₁ drops 14.2 → 2.6 (×5.5). This is the "near-resonance handled by the border" input; 126's "κ₁ ≤ 18" is replaced by **κ₁ = 2.6** (coarse, IND).
2. **Budget (ρ_c = 50, ρ_R = sum of 126's family laws, κ from 1).** Π_k(ε = 0) and the largest ring-relative ε_k with Π_k ≤ 0.1:

   | R_e | k = 0 | k = 1 (bordered) | k = 2 | k ≥ 3 |
   |---|---|---|---|---|
   | 300 | Π 0.27 — **FAILS** for every ε | Π 0.068, ε₁ ≤ 1.0e-2 | Π 0.011, ε₂ ≤ 0.18 | ≤ 5e-4 |
   | **1000** | **Π 0.062, ε₀ ≤ 9.6e-3** | Π 6.0e-3, ε₁ ≤ 3.0e-2 | Π 1e-3, ε₂ ≤ 0.2 | ≤ 5e-5 |
   | 3000 | Π 0.018, ε₀ ≤ 2.1e-2 | Π 6.7e-4, ε₁ ≤ 3.2e-2 | Π 1e-4 | negligible |

   With ρ_c = 90: R_e = 1000 fails k = 0 (Π 0.12 at ε = 0); R_e = 3000 closes (ε₀ ≤ 1.6e-2, ε₁ ≤ 3.1e-2).
   **k = 0 (drag mode, first order) is the only binding harmonic**, exactly as 126 said; k = 1 is no longer marginal once bordered.
3. **Robustness of k = 1.** Even unbordered (κ₁ = 14.2), R_e = 1000 gives Π₁ = 0.033 (ε₁ ≤ 4e-3). At ε = 0, R_e = 1000 tolerates κ₁ up to 44. So the k = 1 verdict at R_e = 1000 does not depend on the coarse-grid border value; at R_e = 300 it does.
4. **Cost, two-level radial layout** (level 1 = existing doc80/L80f core on [1, 100], n = 1449, M = 125, 3.64e5 unknowns/harmonic; level 2 = buffer (100, R_e] carried only for k ≤ 2, since Π_k(R_e = 100) ≤ 5e-3 for k ≥ 3 and the k ≥ 3 wake is e^{−νk²Ω²x}-dead by r ≈ 100–150):

   | R_e | M_out (wake-resolving, Δs/w = 0.71 as L80f at r = 100) | extra unknowns k = 0 / 1 / 2 (× core-harmonic) | total extra |
   |---|---|---|---|
   | 300 | 219 | 0.06 / 0.21 / 0.37 | 0.64 core-harmonics |
   | 1000 | 399 | 0.18 / 1.45 / 2.83 | 4.5 |
   | 3000 | 691 | 0.42 / 7.8 / 15.6 | 24 |

   One-level alternative (M_out everywhere): 1.9× / 4.6× / 13× the core **per harmonic, for all K harmonics** — the two-level layout is the only affordable form above R_e = 300.
5. **RECOMMENDATION: ρ_c = 50, Dirichlet edges per harmonic — R_e = 1000 for k = 0, R_e = 1000 for k = 1 (safe) or 300 (if the fine-grid bordered κ₁ ≤ 3.5), R_e = 300 for k = 2, R_e = 100 (the core edge itself) for k ≥ 3.**
   - Cost: 0.18 + 1.45 + 0.37 ≈ **2.0 core-harmonics** extra (≈ 7.3e5 unknowns), or 0.76 with k = 1 at 300. Versus uniform R_e = 1000 (4.5) or 3000 (24).
   - Per-harmonic edge radii are legitimate for the loop (the Dirichlet edge and 117-R are per harmonic), but the level-2 core then drops the orbit's k-coupling beyond each harmonic's R_e (see SR3).
   - Required inputs: **ε₀ ≤ 9.6e-3, ε₁ ≤ 3e-2 (1e-2 at R_e = 300), ε₂ ≤ 0.18.** ε₀ is the new binding requirement.

## 1. The base-flow factor from the real orbit (`db_meanflow.py`, `db_near.py`) [IND]

- **Base flow.** ū = time mean (k = 0 block) of pol_k16, plus gal_bc's lift (r − 2 + 1/r) sin θ, evaluated with exact basis derivatives on the lr_near grid (1 ≤ r ≤ 40). Checks: Im of the k = 0 block ≤ 1e-16; ψ̄(40, π/2)/40 = 0.989; max wall |ω̄| = 7.93 (steady proxy 7.52: the mean recirculation is shorter, wall vorticity higher, as expected).
- **Operator.** lr_near's per-harmonic ψ–ω linearisation, with Ū → ū and Ω → the orbit's Ω = 0.441435 (lr_near used 0.436271). Walls: Thom; Dirichlet ψ = ψ_r = 0 at R_D = 40 (108 Thm 1-D₂). Norms: L²_σ(D) → L²(D), Lanczos on the normal operator (tol 2e-3). C_prox is Oseen-e₁ on the same grid.
- **Bordered k = 1.** The NK inverse is bordered by the Ω column and the phase row. In the per-harmonic mean-flow model, the Ω column is ∂_Ω of the k = 1 vorticity equation, which is i e^{2x}ω₁ (orbit's k = 1 vorticity, lr_near's r²-scaled row). The phase row is ⟨ψ₁, ·⟩. Both are normalised; the bordered solution's ψ-part is measured in the same norm.
- **Results** in §0.1. Eigen-distances use shift-invert at ikΩ (2 eigs).
- **Grid dependence.** The steady-proxy κ₁ went 4.96 → 17.8 between this coarse grid and the fine one (115 §2.1), so the raw κ₁ = 14.2 may grow. The fine-grid run (0.03/192) was started and killed at the 40-min budget: the node had load ≈ 27 on 2 visible cores (10 % CPU per job). The bordered value is expected to be less grid-sensitive, because the grid sensitivity of the raw norm comes from the exact distance to the eigenvalue, which the border removes. That is an expectation, not a measurement.

## 2. Reflection and gains (from 126, not recomputed)

- ρ_R(k, x = ρ_c/R_e) = Σ_families a x^p with (a, p): k = 0 dip (0.74, 2), **drag (0.30, 1.03)**, W0 (0.042, 2.36); k = 1 dip (0.77, 2), W0 (0.045, 2.65); k = 2 dip (0.79, 2), W0 (0.044, 3.36); k ≥ 3 dip ≈ 0.6–0.7 x². This is the sum of families, which is more conservative than er_budget's max.
- G = 3.7, 1.2, 0.5, 0.026 (interp.), 1.4e-3, 1e-4 for k = 0, 1, 2, 3, 4, 16.
- Assembly: Π_k = G_k κ_k (ρ_R + ε_k) (126 §2, accepted by the referee as bookkeeping). Target Π_k ≤ 0.1.

## 3. Cost model (`db_budget.py`) [IND, estimate]

- **Angular.** The level-2 wake width is w = √(4νr). M_out is set so that Δs/w matches L80f's resolution at r = 100 (Δs = 2π·100/251 = 2.5 = 0.71 w). This gives M_out ∝ √R_e.
- **Radial.** p = 10 elements. For k ≥ 1 the element size is at most the convective wavelength 2π/(kΩ) (14.2 for k = 1, 7.1 for k = 2). For k = 0 the elements are geometric with ratio 1.5. Add 20 dofs for the ν-thin outflow edge layer at the Dirichlet edge.
- **Which harmonics.** Level 2 carries k ≤ 2 only. For k ≥ 3, Π_k at R_e = 100 is ≤ 1.6e-2 (ρ_c = 90) and ≤ 5e-3 (ρ_c = 50).
- **What is counted.** Unknowns only. The level-2 blocks couple all m (wake coefficients), so dense per-element angular blocks cost ∝ (2M_out+1)² per radial dof. At R_e = 1000 this is 6.4× the core's per-dof angular block. This is why k = 1, 2 at R_e ≥ 1000 dominate, and why the per-harmonic R_e choice pays.

## 4. Status table

| item | status | evidence |
|---|---|---|
| κ₁ from the real orbit (mean flow of pol_k16) instead of the steady proxy | **COMPUTED (IND, coarse grid)**: raw 14.2; mean-flow eigenvalue 0.0083 from iΩ | §1, db_near_R40_coarse.log |
| k = 1 near-resonance handled by the Ω-border | **REDUCED (IND)**: bordered κ₁ = 2.6 (per-harmonic mean-flow model, no harmonic coupling) | §1 |
| κ₀ (previously unmeasured) | **COMPUTED (IND)**: 1.07 | §1 |
| Π_k for R_e ∈ {300, 1000, 3000}, ρ_c ∈ {50, 90} | **COMPUTED (IND)**: R_e = 300 fails at k = 0 for every ε; R_e = 1000 closes at ρ_c = 50 with ε₀ ≤ 9.6e-3; R_e = 3000 closes at both ρ_c | §0.2, db_budget.log |
| Cost, two-level layout | **ESTIMATED**: extra 0.64 / 4.5 / 24 core-harmonics; recommended mixed radii ≈ 2.0 | §0.4, §3 |
| Recommendation | **DECISION (fallback)**: ρ_c = 50; R_e(k) = 1000, 1000 (or 300), 300, 100 for k = 0, 1, 2, ≥ 3 | §0.5 |
| Fine-grid κ₁ (raw and bordered) | **OPEN**: killed at budget. Command: `python3 db_meanflow.py 40 0.03 192; python3 db_near.py 40 0.03 192 1` (≈ 30–60 min on a free 32-core slot) | — |
| Certified ρ_R, ε_k, G₀ convergence | **OPEN** (unchanged from 126): certinv2 `--rhs` on the edge trace; G₀ is still box-dependent | 126 §5 |

**Minimal missing input for closing item 2:** the certified ring-relative defect **ε₀ ≤ 9.6e-3** at R_e = 1000 (the only binding constraint), and the fine-grid bordered κ₁ to decide between R_e(k=1) = 300 and 1000.

## 5. Self-referee

- **SR1 (the border is a model).** The true k = 1 block is the harmonic-coupled Floquet linearisation. Here it is the per-harmonic linearisation about the time-mean flow, bordered with the orbit's own ψ₁/ω₁. The Ω column is exact for the k = 1 row of the true Jacobian; the missing piece is coupling through ū_{±1,±2}, which is O(0.35/7.9) relative in vorticity. The 5.5× reduction is therefore indicative of the mechanism, not a certified κ₁. A bordered harmonic-coupled measurement via tr_common's fast_block (k ∈ {0, 1, 2}) is the rigorous version.
- **SR2 (grid).** The coarse grid is 0.06/96. The raw κ₁ at this grid (14.2) is already ≈ the proxy's fine value, but the proxy moved ×3.6 under refinement. The recommendation at R_e = 1000 tolerates κ₁ ≤ 44 at ε₁ = 0, so it is grid-robust. The R_e = 300 option for k = 1 is not.
- **SR3 (per-harmonic edge radii).** Taking different R_e per k truncates the orbit's cross-harmonic coupling terms (ū_j·∇)u_{k−j} for r between the two edges. Beyond r = 300 these terms are O(e^{−νΩ²(r−100)}) ≤ 3e-3 for j = ±1, and O(e^{−4νΩ²(r−100)}) for j = ±2. That is a small residual, but it has to be booked as a diagonal defect in ε. Uniform R_e = 1000 for k ≤ 2 avoids the issue at 4.5 instead of 2.0 core-harmonics.
- **SR4 (inherited from 126).** The inputs carry 126's caveats: ρ_R laws are Oseen-e₁, from a square box at ρ_c = 12, extrapolated as scale-free (valid for dip and drag, which dominate here; the wake families are subdominant at R_e ≥ 300). G₀ = 3.7 is unconverged and falling with box size, so the result is conservative. The referee's T2 objection (the edge is not L_w's DtN) does **not** apply to the Dirichlet fallback: there is no transparency claim, only a reflection coefficient. However, the reflection laws for L_w (mean-flow wake at the edge) versus Oseen-e₁ are not recomputed here. At R_e = 1000 the wake deficit is ≈ 0.06, which is a small coefficient perturbation.
- **SR5 (cost model).** The cost is an estimate of unknown counts from resolution rules calibrated on L80f. No level-2 mesh was built, and the angular-resolution constant 0.71 is L80f's choice, not a convergence study.
- **Reproduce.** `python3 db_meanflow.py 40 0.06 96; python3 db_near.py 40 0.06 96 1 0 2; python3 db_budget.py`.
