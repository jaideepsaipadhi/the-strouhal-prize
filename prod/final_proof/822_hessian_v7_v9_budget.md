# 822 — Hessian Lanczos on v7–v9; split budget closes at 0.15 vs 0.28 if the tail singular value is below 33.6

Per-direction ‖H_i‖ (12 Lanczos steps, converged to 4 digits):

| i | σ_i | ‖H_i‖ | σ_i‖H_i‖ |
|---|-----|-------|----------|
| 7 | 38.4 | 0.892 | 34.3 |
| 8 | 23.4 | 0.761 | 17.8 |
| 9 | 11.2 | 0.935 | 10.5 |

(v10 skipped: its Ritz value 1.0 is unconverged.) Together with v1–v6 (819): √Σ(σ_i‖H_i‖)² = **338**.

Split: Z₂_A ≤ 1.06 · √(338² + (σ_tail · Z₂⁰)²), Z₂⁰ = 60.9, with Y_A = 6.36e-5 (821).

| σ_tail | Z₂_A | 2·Y_A·Z₂_A |
|--------|------|------------|
| 17 (β₁₀) | 1154 | **0.147** |
| 23.4 | 1553 | 0.198 |
| 33.6 | 2200 | 0.28 (break-even) |

So the budget closes with margin about 1.9 at the natural tail estimate. The remaining gap is one question: **is σ₁₀(A) < 33.6?**
The Ritz values 665.8 … 11.2 come from 10 GKL steps. Extreme Ritz values converge from inside, so a singular value above 33.6 missed by the Krylov space can't be ruled out yet. That would need a fifth value between 38.4 and 33.6 that the start vector barely touched.
Certifying it is a deflated power or GKL restart on (I − P₉)A: run until the top value is settled, and accept if it is < 33.6.
The direct sample Z₂_A ≥ 94.7 (821) sits far inside the threshold, which is consistent.
