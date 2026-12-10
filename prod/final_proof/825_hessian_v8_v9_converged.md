# 825 — Hessian on the converged v8 and v9: budget 0.19 (tail = σ₁₀ Ritz) to 0.25 (tail = σ₁₀ upper residual bound)

Re-run of Hessian Lanczos on the step-15 Ritz vectors (12 steps each):

| i | σ_i | ‖H_i‖ | σ_i‖H_i‖ |
|---|-----|-------|----------|
| 8 | 27.6 | 0.629 | 17.4 |
| 9 | 26.1 | 0.739 | 19.3 |

(Step-10 values were 17.8 and 10.5, from poor vectors.) Combined over v1–v9: √Σ = **338.4**.

Tail = σ₁₀. Its Ritz value is 22.6 with a residual bound of 7.6, so σ₁₀ ∈ [15, 30.2] as a Ritz-interval statement. Z₂⁰ = 60.9, Y_A = 6.36e-5, the 1.06 correction factor applies, and the threshold is 0.28:

| σ_tail | Z₂_A | 2·Y_A·Z₂_A | margin |
|--------|------|------------|--------|
| 22.6 (Ritz) | 1503 | **0.191** | 1.47 |
| 30.2 (Ritz + residual) | 1982 | 0.252 | 1.11 |

Both close. Break-even σ_tail is 33.6, unchanged.

The only uncertified link in the Z₂ chain is still "no singular value of (I − P₉)A above 33.6". Fifteen GKL steps found a cluster at 27 and values decreasing beyond it. Turning that into a proof needs an a-priori operator bound on the complement, for example ‖(I−P₉)A‖ ≤ ‖(I−P₉)A(I−P'₉)‖ + leakage, with the first factor bounded by a Neumann series on a contracting tail.
