# 531 — Z₂ of the period map, measured: ‖D²Φ_T[v, v]‖ ≈ 0.1–0.33 per unit v (L²), far below the crude 10²–10³ of 530

## Method
- **Stepper change.** integ6c gained `NONLIN=1`, which adds the perturbation's self-advection u·∇ω (f3·f1 − f4·f2, the same convention as the base terms).
  The stepper then integrates y′ = DF y + B(y, y) about x̄, with no residual forcing.
- **Second variation by symmetric differences.** D²Φ_T[v, v] = (Φ(εv) + Φ(−εv))/ε², with ε = 1e-3. Since Φ(0) = 0, no base run is needed.
- **Model and directions.** RO = 60, velocity sponge on [48, 60] (the 522 model). Two Krylov directions of unit G (L²) norm. Four runs of one period, about 180 s each.

## Result (G = |u|_L² norm)
| direction | ‖Mv‖ | ‖D²Φ_T[v, v]‖ | check: quadratic part/linear part at ε |
|---|---|---|---|
| V₀ (smooth random start) | 1.065 | **0.333** | 1.56e-4 ≈ ε·0.33/(2·1.07) ✓ |
| V₅ (Krylov, wake-weighted) | 0.608 | **0.098** | 8.0e-5 ✓ |

The scaling check confirms that the symmetric part is genuinely O(ε²) and not round-off.

## Why the crude bound was so far off
The bound T·L·Φ*³ ≈ 10²–10³ in 530 chained worst-case norms: H¹ Ladyzhenskaya at every instant, times transient growth, times the period length.
The period map smooths parabolically, so B(v, v) of a smooth v is O(1)·|v|². The 2π/Ω integration does not accumulate, because the response to the
quadratic forcing is damped like any other forced response (523: the non-amplitude part saturates). **In L² the shooting map is a smooth map with
D²Φ_T = O(0.3).**

## NK budget, shooting form (L² throughout; the smoothing of Φ_T makes L² admissible)
| quantity | value | source |
|---|---|---|
| Y₀,s | ≈ 4e-5 | 530 (from 526/527) |
| b_s = ‖(I − M)⁻¹‖ (bordered) | 4.5, up to 17 with the amplitude mode | 523/524 |
| Z₂,s | ≈ 0.33 sampled. Allow ×10 for the worst direction: **3** | 531 |
| 2Y₀,s·b_s·Z₂,s | 2·4e-5·17·3 = **4e-3** | |

Against (1 − Z₁)² ≈ 0.4–1, **the margin is about 100×.** This is now a proxy budget: Z₂ is sampled, not a supremum, and b and Y₀ are proxies.

## Remaining for a real proof
1. Z₂ as a supremum, via a rigorous a-priori bound on D²Φ_T in L². This works through the energy method: the stretching integral plus smoothing.
   A ×100 margin lets a crude bound do.
2. Z₁ for the shooting form: (I − M_N)⁻¹ against the true M, with the spatial tail and the integrator defect (530).
3. b_s rigorous: a finite-dimensional bound on (I − M_N)⁻¹ plus the tail via Gronwall.
4. The validated integrator: an off-node defect in V′ and interval arithmetic.
