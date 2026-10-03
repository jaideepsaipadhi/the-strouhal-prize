# 308 — Item 5 (a_U + sup|w_A| ≤ 0.0633 at R₀ = 300, D = 1.47) and the Item 3 remainder (Y₀^e Ω-class script)

Inputs: 292 + Referee, 273, 277 + Referee R1, 281, 291, 297, 261 §3.2 + R6/R7, 257 §3.2, 302 §2, 105 v66.
Scripts are in `scripts/a308/`:
- `au308.py` → `au308.log` (arb arithmetic; the C_U input is IND, so results are IND)
- `y0e308.py` → `y0e308_test.log` (float, IND, plumbing)

Nothing else is edited.

## 0. Verdict
| item | status |
|---|---|
| 5. a_U + sup\|w_A\| ≤ 0.0633 | **REDUCED, not proved.** The requirement is reduced to the explicit inequality (★) below, in named orbit quantities. At the provisional A₁(300) ≈ 0.50, ρ = 1: model c_N passes with wide room. The modulus c_N = 0.97 passes with **only 1.9e-4 of room**. The Thm-A c_N = 7.47 fails by ×7.7. |
| 3 remainder. Y₀^e in n_Ω | **Script written and tested for plumbing** (R = 100/200/300 checkpoints). The production number is pending on the pod. The beyond-R_G part (Y-ext) is still OPEN and decisive. |

## 1. Item 5

### 1.1 The w̃ transfer, booked honestly (answers 277 R1)
Split: w_A = w_R + w̃ on D. Here w_R = K∗(ω_R1_{x≥R₀}) (277 1a), and w̃ = h + K∗(ω̃1_D), with h harmonic.

1. **Line trace.** ω_R has zero trace at x = R₀ (254, 277 §1.1). So the x = R₀ line trace of ω̃ equals that of ω_A minus nothing: it is the residual strip vorticity.
   - K_line therefore uses √(Ñ0Ñ1) (residual-sized), **not** √(N0N1)(w_R).
   - The 261 R6 term 0.394√(N0N1) does **not** come back for w_R.
2. **Arc trace.** This is where the transfer happens. Apply the max principle on D (BS∞, 277 §2):
   sup_D|h| ≤ max_{r=R₀}|h| ≤ a_in^∂ + sup_arc|w_R| + sup_arc|K∗(ω̃1_D)|.
   - The circle r = R₀ lies in the closure of U, and Lemma W's sup is attained at the corner (R₀, 0), which is on the circle.
   - So **sup_arc|w_R| ≤ C_U N0R**. w_R enters a second time, through h.
3. **Strip sup of w_R** (x ≥ R₀), similarity readout:
   - u_x = ∂_yΦ_R = ν^{−½}x^{−1}φ_R and |φ_R| ≤ √(N0N1)w^{−½}. This gives |u_x| ≤ ν^{−½}R₀^{−1}ρN0R = **0.019003ρN0R** (arb, assuming w ≥ 1 as in 243).
   - u_y is O(R₀^{−3/2}). It is booked as a slack of 1e-3·N0R.
   - The frozen-x BS gap is a w̃ datum (277 1a).
4. **w̃'s own Biot–Savart part.** This is 261 §3.2 applied to w̃. Let Ñ0, Ñ1 be w̃'s strip norms, and use the same coefficient on the strip (IND assumption):
   E := a_in^∂ + 2[0.0490Ñ0 + 0.0519√(Ñ0Ñ1)] + 13.83·max(0.0285√(Ñ0Ñ1), 3.471e_in) + 445.3Σ_U(1.15).

Assembly, with T := a_U + sup_{x≥R₀}|w_A| (257 §3.2):
- a_U ≤ C_U N0R + (C_U N0R + E) = 2C_U N0R + E
- sup_strip|w_A| ≤ (0.0190ρ + 0.001)N0R + (C_U N0R + E)

**(★) T ≤ κ(ρ)·c_N·A₁² + 2E ≤ 0.0633**, where κ(ρ) = 3C_U(ρ) + 0.019003ρ + 0.001 = 0.13387 + 0.12639ρ, and C_U(ρ) = 0.04429 + 0.03579ρ (277, IND).

- This is ×3.25 the single-count C_U = 0.0801 that 292's table used.
- 292's table undercounted, because it booked neither the arc transfer nor the strip sup.

### 1.2 Numbers (`au308.log`)
| ρ | κ | largest c_N at A₁ = 0.50, E = 0: for 0.0633 / for 0.0911 (zero ln B margin) |
|---|---|---|
| 0.5 | 0.1971 | 1.285 / 1.849 |
| **1** | **0.2602** | **0.973 / 1.400** |
| 1.5 | 0.3234 | 0.783 / 1.127 |
| 2 | 0.3866 | 0.655 / 0.943 |

| c_N (ρ = 1) | T at A₁ = 0.45 / 0.50 / 0.55 | largest A₁ (E = 0) |
|---|---|---|
| 0.023 (model) | 0.0012 / 0.0015 / 0.0018 | 3.25 |
| 0.15 (model) | 0.0079 / 0.0098 / 0.0118 | 1.27 |
| 0.97 (modulus) | 0.0511 / **0.0631** / 0.0764 ✗ | **0.501** |
| 7.47 (Thm-A) | 0.39 / 0.49 / 0.59 ✗ | 0.18 |

- **E at provisional inputs.** With Ñ0 = Ñ1 = 2e-5 (261 R7, IND) and a_in^∂ = e_in = Σ_U = 0, E = 1.2e-5, which is negligible.
- **What E can afford.** For the c_N = 0.97 row there is essentially no room: 2E ≤ 1.9e-4 means Σ_U ≤ 2e-7 and a_in^∂ ≤ 1e-4. For model c_N, E can be up to ≈ 0.027.

### 1.3 Status
- **What is analytic / arb.** The structure of (★) is analytic: max principle, the zero line trace of ω_R, the similarity readout. The arithmetic is arb.
- **IND inputs.**
  - C_U: a float quadrature. The arb B&B is routine but not written (277).
  - The strip coefficient for w̃'s BS part.
- **Orbit sups that cannot be avoided:**
  - c_N and ρ (from the direct w_R enclosure);
  - A₁(300);
  - Ñ0, Ñ1, e_in, a_in^∂;
  - Σ_U(1.15). Σ_U is OPEN (the street-on-U gap of 242).
- **Expected outcome.**
  - It passes if the POD w_R enclosure lands at c_N ≲ 0.5, which is anywhere in the model range.
  - With the modulus c_N = 0.97 it is a coin-flip on A₁(300) and ρ. It needs A₁ ≤ 0.50 and ρ ≤ 1 exactly.
  - It passes the zero-margin cap of 0.0911 for c_N ≤ 1.40.
  - Thm-A c_N fails.
- The 0.011 M″ budget is not used here. It stays a separate condition, and under (★) it would need c_N A₁² ≲ 0.011/(2C_U + …).

## 2. Item 3 remainder: Y₀^e Ω-class script (`y0e308.py`)

**Method** (302 §2, natural route):
- Residual. The strong vorticity residual is r_w = Ω∂_τζ + u·∇ζ − νΔζ, with ζ = −Δψ_tot. This is the curl of gal_core's velocity-form F. It is evaluated from exact basis derivatives d ≤ 4 plus ψ_base on a (τ, θ) FFT grid, in radial chunks.
- Representative. m_k = ∇^⊥ψ_h on [ρ_a, R_G], where −Δψ_h = r_w,k/(ik) and ψ_h = 0 at ρ_a and R_G.
  - This choice is admissible: the curl-free remainder is a gradient.
  - It uses a second-order FD solve, which is converged: NR 6000 vs 12000 differ by 1e-4 relative.
- Cost. Per k:
  - O1 = ‖∇h_k‖_{L²[ρ_a, R_G]};
  - O2 = sup_ring|h_k|, sup_ring|ψ_h|/r (Wiener sums over m);
  - cost_k = O1 + 14.011·O2a + 133.05·O2b.
- Output. **Y₀^{e,Ω}/θ ≤ λ_Ω Σ_{k≥1} 2(1+k)·cost_k.** This uses ℓ¹ weights at every k, which upper-bounds 105's ℓ¹/ℓ² split.

**Plumbing test** (coarse checkpoints, K = 2, M = 24; residuals are O(0.1) because these checkpoints are under-resolved, so the values are meaningless):

| orbit | R_G | ‖r_w,1‖ | Y₀^{e,Ω}/θ |
|---|---|---|---|
| r100 | 100 | 0.37 | 3.49 |
| r200 | 200 | 0.17 | 1.77 |
| r300 | 300 | 0.23 | 1.44 |

**Pod command:**
```
cd /root/cyl/prod/final_proof/scripts/a308
GAL_R=300 OMP_NUM_THREADS=1 NR=6000 CHUNK=100 python3 y0e308.py $ORBIT_NPZ   # -> y0e308_<orbit>.json
```
- GAL_R is checked against meta R.
- Memory is ≈ K(2M+1)·NR·16 B for r_w: 1.9 GB at K = 16, M = 603, NR = 6000. Use NR = 3000 if memory is tight.
- Also run with NR = 12000 as a convergence check.

**Status: REDUCED.** The number is FLOAT/IND. Promoting it would need an arb-enclosed residual (the gs_sup machinery) and an interval ODE solve. It covers r ≤ R_G only: the r > R_G part of (O1), and (O3), remain Y-ext (OPEN, decisive).

## 3. Honest summary
- Neither item is closed.
- **Item 5.** It is now one explicit inequality (★). The bound got worse by ×3.25 against 292's accounting, because 277 R1's transfer and the strip sup are now booked. It passes only for model c_N, and at c_N = 0.97 it is marginal (+1.9e-4).
- **Item 3.** It has a working pipeline script awaiting the production orbit. Its output does not touch Y-ext.
