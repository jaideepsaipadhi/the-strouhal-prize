# 472 — The 471 levers, checked: an earlier far-wake start is dead; NK-norm decoupling is partial (90 → 33)

## Lever 1: start Z3 at X ≈ 40 — DEAD

Theorem A (group A, A_ROUND4) is a perturbation theory about the Gaussian deficit, with ε₀ = A/√R0 and A = 2.144.

| R0 | condition / constant | status |
|---|---|---|
| — | **R0 > (2A·C_T̃)² = 66.9** (ε₀C_T̃ < ½) | hard threshold |
| 200 | Γ_1 = 2.09 | fine |
| 100 | Γ_1 = 9.59 (round-3 formulas fail; sharp version 8.17) | degraded |
| 40 | ε₀ = 0.34, against the threshold ε₀ < 0.262 | outside the theory |

At x ≈ 40 the street is also not a small perturbation of the Oseen wake. **The mid field must reach X ≥ 100 in practice**, so L = X − X0 ≈ 90 stays.

## Lever 3: keep the weight out of NK — PARTIAL

The idea: run NK in the unweighted norm. The weight then enters only through the Q-part of the linear certificate, as a norm conversion.

- With P the weighted slow space (η = 0.15), the **unweighted** comparison form on its complement has λ_min ≈ **−0.18** (ranks 16, 24, 32 give −0.187, −0.181, −0.179). So unweighted energy can grow, with γ ≈ 0.18.
- For Q-data, ‖R^k‖_u ≤ min(e^{γt}, e^{ηL}e^{−δt}). The crossover is at t* = ηL/(γ+δ), which gives

  **amplification ≤ exp(γηL/(γ+δ))** instead of exp(ηL).

| δ = η | old e^{ηL} | new |
|---|---|---|
| 0.05 | 90 | **33** |
| 0.1 | 8100 | 330 |

- The cost does not change, because K only picks up the transit periods.
- The working point stays at **δ = 0.05, about 1.7·10³ period-integrations**. The b-inflation goes down to **≈ 33**.

## What now dominates feasibility

NK needs 2bLY < 1, and the certificate's contribution to b is now about 33 × (the Floquet part). So **the orbit residual Y is the binding quantity**, and the unexplained gal–W overlap gap of about 1e-3 is a certification blocker.

Further cuts to the certificate would come from:
- **(i) a sharper unweighted transient bound.** The bound γ ≈ 0.18 is energy-crude; the true convective growth over the transit could be much smaller. A pseudospectral or resolvent bound along characteristics would help. **[O]**
- **(ii) shrinking the near field below b = 7.** A non-annular Z1 hugging the cylinder plus the bubble has about 5× less area. That would roughly halve the cost, at the price of non-separable tail machinery. **[O]**
