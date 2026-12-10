# 823 — GKL to 13 steps: the tail sits around 20–25, below the 33.6 break-even, but still creeping up

Ritz singular values of A by GKL step:

| step | σ₆ | σ₇ | σ₈ | σ₉ | σ₁₀ | β |
|------|----|----|----|----|-----|---|
| 10 | 43.5 | 38.4 | 23.4 | 11.2 | — | 17.3 |
| 11 | 44.4 | 38.7 | 26.8 | 18.5 | 8.4 | 11.3 |
| 12 | 44.4 | 38.7 | 27.3 | 20.6 | 14.4 | 13.8 |
| 13 | 44.4 | 38.7 | 27.5 | 23.6 | 19.1 | 12.8 |

σ₁–σ₇ are converged. σ₈ is nearly converged (≈ 27.5). σ₉ and σ₁₀ are still climbing, by about 3 and 5 per step.

**Effect on the split (822).** The Hessian runs used the step-10 Ritz vectors. v1–v7 are fine. The step-10 v8 and v9 were poor approximations: their Ritz values have since moved from 23.4 to 27.5 and from 11.2 to 23.6. So the honest "tail" is ‖(I − P₇)A‖ restricted away from v1–v7, which is ≈ σ₈ ≈ 27.5 (the v8 and v9 Hessian terms are then absorbed into it):
  Z₂_A ≤ 1.06·√(336² + (27.5·60.9)²) ≈ 1.06·1708 = 1810 → **2·Y_A·Z₂_A ≈ 0.23 vs 0.28, margin ≈ 1.2.**
If σ₈ is re-certified and the Hessian is recomputed on the converged v8 and v9, the tail drops to σ₁₀. Using σ₁₀ ≈ 20–25 gives a budget of about 0.18–0.21.

**What would sink it:** a singular value above 33.6 beyond σ₇ that GKL hasn't found yet. With σ₈ converged at 27.5, Ritz values interlace, so this would require a missed value. That is unlikely but unproven. Continuing GKL to 16 (running, about 75 min per step).
