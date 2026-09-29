# 134 — Wake edge: Oseen-e₁ DtN versus the true mean-wake operator at r = R₂ (round v27, item 2, core edge)

Owner: this file, `scripts/we_*.py`, and their logs. **02 and gal/* are untouched.** Labels: PROVED / IND (float, indicative) / OPEN.
Answers REFEREE "124/126/127" on 126: *"the gal_bc edge is the exact DtN of Oseen-e₁, not of L_w; the wake deficit is about 0.2 at r = 100, so the mismatch is O(1)."*

| script | log | what |
|---|---|---|
| `we_mean.py` | (cache `we_mean_cache.npz`) | time-mean wake of **pol_k16** (k = 0 harmonic + ψ_base) on r ≤ 100, continued for r > 100 by a Gaussian far wake (F = C_d = 1.3909, virtual origin x₀ = 61) plus a source potential; blended on [80, 100] |
| `we_solve.py` | `we_sweep_fx.log`, `we_sweep_fy.log`, `we_conv_fx.log`, `we_wfrac_fx.log`, `we_sweep_fy_k0R100.log` | per k: TRUE (L_w everywhere) vs HYBRID (L_w for r < R₂, Oseen-e₁ for r > R₂) ⇒ reflection ρ_R |
| `we_table.py` | `we_table.log` | tables and slopes |

## 0. Verdict

1. **The referee's O(1) mismatch is real, but it does not reflect.** The O(1) mismatch lives downstream, and only about 10⁻³ of it comes back to the core ring.
   - The wake-operator mismatch the referee describes is present. Measured on the far ring [1.5, 2]R₂ at R₂ = 100, the relative difference between the TRUE and HYBRID solutions is:
     - **0.10** at k = 0;
     - **1.7–2.1** at k = 1, which is the O(1) the referee predicted.
   - What 117-R needs is the difference on the **core ring S₁**, and that is small (item 2).
2. **Wake-edge reflection at R₂ = 100 (IND).** Maximum over the drag and lift forcings, with S₁ = [37, 50]:

   | k | 0 | 1 | 2 | 4 | 16 |
   |---|---|---|---|---|---|
   | ρ_R^wake | **2.0e-3** | **4.0e-4** | 1e-6 | 3e-6 | 7e-7 |

   All of these are below 126's allowed ρ_R (8e-3 at k = 0, 7e-3 at k = 1) and add at most 25 % to it at k = 0.
3. **The mechanism, which explains the smallness.**
   - The coefficient change (ū − e₁ in the wake beyond R₂) acts on fields that are already downstream of S₁. The vorticity it produces is convected away.
   - Only its Biot–Savart/pressure trace reaches back to S₁. That trace has no monopole, because the injected circulation is ∫curl = 0, so it decays like a dipole.
   - Measured law: fixed ring ∝ (ρ_c/R₂)^{1.9} (k = 0), and scaled ring ρ_c = R₂/2 ∝ R₂^{−0.76} (from the slow decay of the wake-deficit amplitude).
4. **Choice: R₂ = 100 is kept. No wake DtN is needed at this precision.**
   - A transparent wake edge can be built, per k, as the Schur complement of the exterior L_w discretisation onto the edge ring (that is exactly what TRUE computes). It buys at most 2e-3 at k = 0.
   - What still separates the edge from transparency is **126's row-A incompleteness** (the exterior Biot–Savart term on vortical families). That is independent of the wake coefficients, and it stays OPEN with its 8e-3 Dirichlet proxy.

## 1. Setup [IND]

**Operator.** Per harmonic k (λ = ikΩ, Ω = 0.441435 from pol_k16), in perturbation vorticity form:

  λω + ∂₁ω − νΔω + curl(M·Bu) = curl f,  Bu = (ū − e₁)·∇u + u·∇ū,  u = ∇^⊥ψ,  ω = −Δψ.

- curl(M·Bu) = M[(ū − e₁)·∇ω + u·∇ω̄] + ∂₁M(Bu)₂ − ∂₂M(Bu)₁. This is exact for a smooth mask M, so the operator switch creates no spurious interface vorticity.

**The two problems.**
- **TRUE:** M = χ_in(r). This is L_w everywhere, which is the transparent reference (T2).
- **HYBRID:** M = χ_in·χ_out, where χ_out switches to 0 across R₂ ± 0.02R₂. The Oseen-e₁ solve outside R₂ *is* the exact Oseen-e₁ DtN, so HYBRID restricted to r < R₂ is the core solution with a perfect gal_bc edge.
- d = u_HYB − u_TRUE, and ρ_R = ‖d‖_{H¹(S₁)}/‖u_TRUE‖_{H¹(S₁)}, which is 126's definition.
- χ_in removes the near-body mean flow on r < 6–9 (no cylinder in the model). Near-core effects stay in κ_k (115, 126 SR1).

**Mean flow.**
- pol_k16's k = 0 field matches a Gaussian wake with virtual origin x₀ = 61 to 0.02 (axis deficit 0.177 at x = 99, against 0.175 for the model; `python3 we_mean.py`).
- So the real wake at r = 100 is wider and shallower than laminar Oseen (0.22), and it carries the Reynolds-stress spreading.
- For r > 100 the model is used, symmetrised in y.

**Forcing.**
- A unit Gaussian force at the origin (σ = 1), in two directions:
  - **fx** (drag, the ψ-odd fold);
  - **fy** (lift, the ψ-even fold).
- The y-parity fold A_half = R·A·E is exact for symmetric data and halves the LU.

**Discretisation.**
- Stretched tensor FD grid (h₀ = 0.4, growth 10 %), with the grid refined to wavelength/8 over the viscous decay length for k ≥ 1.
- ū₁∂₁ uses a second-order backward stencil; everything else is central.
- Box [−2R₂, 3R₂] × [±2R₂] (at least 300/400). ψ = 0 on the box; ω = 0 at inflow and on the sides; ω_x = 0 at outflow. The box is common to TRUE and HYBRID.
- Sparse LU with residual ≤ 4e-13 in every run.

## 2. Results (`we_table.log`) [IND]

**ρ_R on S₁ = [37, 50] (the ring fixed at the 126 layout)**, fx / fy:

| k \ R₂ | 100 | 200 | 500 | 1000 | slope |
|---|---|---|---|---|---|
| 0 | 2.0e-3 / 1.2e-3 | 3.6e-4 / 2.9e-4 | 7.5e-5 / 8.0e-5 | 2.5e-5 / 2.9e-6 | −1.9 / −2.5 |
| 1 | 3.9e-5 / 4.0e-4 | 1.3e-7 / 4.7e-6 | 4e-10 / 1e-8 | 3e-11 / 4e-10 | ≈ −6 |
| 2 | 1.0e-6 | 3.2e-8 | 8e-10 | 3e-11 | −4.4 |
| 4 | 2.6e-6 | 6.3e-8 | 1.9e-9 | 7e-11 | −4.5 |
| 16 | 6.6e-7 | 1.5e-8 | 4.5e-10 | 2e-11 | −4.4 |

**ρ_R on the scaled ring S₁ = [0.37, 0.5]R₂**, fx / fy. This is the case where ρ_c grows with R₂.

| k \ R₂ | 100 | 200 | 500 | 1000 |
|---|---|---|---|---|
| 0 | 2.0e-3 / 1.2e-3 | 9.2e-4 / 5.5e-4 | 5.2e-4 / 3.5e-4 | 3.3e-4 / 2.2e-5 |
| 1 | 3.9e-5 / 4.0e-4 | 1.4e-6 / 3.0e-5 | 3.1e-7 / 3.3e-6 | 1e-7 / 3e-7 |
| ≥ 2 | ≤ 2.6e-6 | ≤ 8.8e-7 | ≤ 1.8e-7 | ≤ 3.4e-8 |

**Downstream mismatch on the far ring [1.5, 2]R₂**, k = 0 / k = 1 (fx): 0.096 / 1.67 at R₂ = 100 and 0.031 / 7e-6 at R₂ = 1000.

**Checks.**
- Refinement (h₀ 0.3, growth 7 %, box [−3, 4] × ±3R₂, λ/12): k = 0 changes 2.005e-3 → 2.028e-3 (+1 %). k = 1 changes 3.9e-5 → 6.1e-5, so it is not converged, but it is 2 orders below the budget.
- Switch width 0.02R₂ → 0.06R₂: k = 0 changes 2.01e-3 → 1.91e-3 (R₂ = 100) and 3.28e-4 → 3.13e-4 (R₂ = 1000).

## 3. Choice of R₂ and the budget update

- **R₂ = 100 is kept** (126 layout: ρ_c = 50, ρ_c′ ≈ 37).
- The wake-coefficient part of the edge mismatch is ρ_R^wake ≤ 2e-3 (k = 0) and ≤ 4e-4 (k = 1), IND. It enters 126's budget additively:
  - Π₀ ≈ G₀κ₀(ρ_R^rowA + 2e-3 + ε₀);
  - Π₁ ≈ G₁κ₁(ρ_R^rowA + 4e-4 + ε₁).
- At k = 1 it costs 1.2·18·4e-4 ≈ 9e-3 of the 0.1 target. That is not binding.
- Going to R₂ = 200 halves the k = 0 term and removes the k = 1 term (5e-6). Nothing in this item forces that.
- The Dirichlet fallback of 126 (R_e ≥ 10.4ρ_c) is unaffected; its reflection is drag-dominated and far larger.

## 4. Status table

| item | status | evidence |
|---|---|---|
| Referee's "Oseen-e₁ DtN ≠ L_w DtN ⇒ O(1) reflection" | **REDUCED/REFUTED (IND)**: the mismatch is O(1) downstream (far ring 0.1–2.1) but reflects to S₁ at ≤ 2e-3 (k = 0), ≤ 4e-4 (k = 1), ≤ 3e-6 (k ≥ 2) at R₂ = 100 | §2, we_sweep_*.log |
| ρ_R^wake per k ∈ {0, 1, 2, 4, 16} × R₂ ∈ {100, 200, 500, 1000} | **COMPUTED (IND)**, two forcings, converged to about 1 % at k = 0 | §2, we_table.log, we_conv_fx.log |
| Mechanism (zero-circulation, dipole-type return) | **IND** (heuristic; fits slope −1.9 on a fixed ring) | §0.3 |
| Transparent wake edge | **FORM available** (exterior L_w Schur complement = TRUE); **not needed** at 2e-3 | §0.4 |
| R₂ choice | **DECISION: R₂ = 100 stands** for the wake-coefficient part | §3 |
| Total edge transparency | **OPEN**: 126 row-A Biot–Savart completion; certification of ρ_R (certinv2 `--rhs`) | 126 §3 |

## 5. Self-referee

- **SR1 (model).**
  - The linearisation is about the **time-mean** flow per k. The true Jacobian couples k ↔ k ± 1 through the orbit's oscillation, which is O(0.7) near the core but decays downstream.
  - The edge mismatch at r ≈ 100 from harmonic coupling (the k = 1 fluctuation of the wake at x = 100) is **not** included. It is the same kind of downstream coefficient term, and I expect it to return by the same mechanism, but that is unmeasured.
- **SR2 (mean beyond 100).**
  - For r > 100 the mean is a fitted Gaussian plus source model, not pol_k16, whose domain ends at 100. So the R₂ ≥ 200 rows depend on the model.
  - The R₂ = 100 row depends on it only for the exterior, which is exactly the region whose operator the hybrid switches off.
- **SR3 (near core).** No cylinder is modelled, and the mean flow is cut for r < 9. ρ_R is a ratio on S₁ ⊂ far field. Near-body amplification belongs to κ_k and G_k (126), which are unchanged here.
- **SR4 (resolution at k ≥ 1, large R₂).** Beyond X_k = 3/(νk²Ω²) the grid does not resolve the k-wave. So the k = 1 values at R₂ ≥ 500 underestimate the wake-borne part. They are bounded physically by the e^{−R₂/167} wave decay and are irrelevant to the choice.
- **SR5 (fy, k = 0, R₂ = 1000).** The value drops non-monotonically (3.5e-4 → 2.2e-5). I suspect far-box effects in the even fold; it is not investigated, and it is not binding.
- **SR6 (reproducibility).** A log bug in the first fy run (`we_sweep_fy_k0R100.log`): there `edge_fy` = the far-ring value. It is fixed in the script, and all tables come from the rerun logs.

**Reproduce:**
- `cd scripts; python3 we_solve.py 0,1,2,4,16 100,200,500,1000 '{"forcings":["fx"],"frac":0.1,"h0":0.4,"box":[2,3,2]}'`. This takes about 1–5 min per case on an idle 2-core box.
- Run the same command with `fy`.
- Then `python3 we_table.py`.
