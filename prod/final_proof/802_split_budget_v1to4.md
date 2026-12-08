# 802 — Split budget with the top four singular directions: residual side ≈ 0, quadratic side ≈ 9 and growing

Singular triples from GKL step 5 (801): σ = 665.8, 282.5, 152.1, 87.6 (σ₅ ≈ 45, unconverged).

Residual (790 machinery, rv*.py; ‖r‖_D = 1.26e-2):
| i | vᵢ·r | σᵢ|vᵢ·r|/‖r‖ |
|---|---|---|
| 1 | −3.44e-7 | 0.018 |
| 2 | 3.35e-7 | 0.0075 |
| 3 | −1.59e-6 | 0.019 |
| 4 | −7.61e-7 | 0.0053 |
α_r (k=4) = 0.028. Every top direction is orthogonal to the residual to ~1e-4: the residual side is settled.

Quadratic (z2v1 per vᵢ, 22 directions each; ratio = σᵢ|vᵢ·D²[x,x]|/‖D²[x,x]‖_D; z2post_all.py):
| direction | v₁ | v₂ | v₃ | v₄ | combined |
|---|---|---|---|---|---|
| E 1.000 (phase) | 4.20 | 0.84 | 1.28 | 3.07 | 5.43 |
| E 0.792+0.099i | 3.03 | 0.06 | 1.75 | 2.20 | 4.13 |
| band 0.777 | 2.92 | 1.87 | 1.06 | 2.83 | 4.59 |
| band 0.721 | 1.46 | 1.19 | 0.14 | 5.59 | 5.90 |
| band 0.585 | 1.17 | 1.07 | 0.09 | 8.56 | **8.71** |
| band 0.571 | 0.08 | 1.03 | 1.01 | 6.97 | 7.12 |
(others ≤ 3.5). The per-direction contribution does NOT fall with σᵢ: v₄ (σ = 88) contributes up to 8.6.
Lower directions are less large-scale and see the nonlinearity more.

Budget. Taking the tail to k ≈ 10 (σ₁₁ ≲ 3) and extrapolating the quadratic sum (√k growth of comparable
terms): α₂ ≈ 12–15. Then (σ_{k+1} + α_r)(σ_{k+1} + α₂) ≈ 3 × 16–18 ≈ 48–54, against
(1−Z₁)²/(2Y₀Z₂) = 29.8 at Y₀ = 4e-5 — **short by ≈ 1.7×**.

The lever is now modest: Y₀. The refined orbit f already has Y = 1.5e-5 (712; 790 used R48M176 at 4e-5-class).
At Y₀ = 1.5e-5 the threshold is 0.281/(2·1.5e-5·118) = 79 > 54: **closes with margin ≈ 1.5** on these estimates.
To make it a proof: (a) take the linearization at f and re-measure Y₀ = ‖r‖ there (also re-check α_r with f's
residual); (b) σ₅…σ₁₀ and their vᵢ (GKL ~6 more steps) with α₂ per direction; (c) certified sup for α₂
(Hessian Lanczos of each vᵢ·E) replacing the 22-direction sample.
