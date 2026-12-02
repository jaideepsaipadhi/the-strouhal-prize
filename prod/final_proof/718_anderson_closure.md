# 718 — Anderson on the closure loop: gluing term 1.32e-4 → 2.6e-5 in one round; Y now fits the corrected budget (pending W)

Anderson(1) on G(g) = g(W(orbit(g))) with residuals r₁ = W₂ − W₁, r₂ = W₃ − W₂, weighted by 1/|m| (gluing cost ~ δg/|m|):
α = 0.349 (gA), 0.449 (gB), g₄ = (1 − α)W₃ + αW₂. **α > 0 means the residuals alternate:** an eigenvalue of the closure map near −1
(as 508 found at R = 100), which is why plain Picard crawled.

Round 4 (gal from g₄: Newton 2.4e-5 → 2.4e-6 → 9.9e-7; W₄; glue2.py on g(W₄) − g₄, d = 4):
| | ‖(∂_t + Ū·∇)(χδψ)‖ | ν‖ω_c‖ | gluing total |
|---|---|---|---|
| round 3 (plain) | 1.28e-4 | 3.4e-6 | 1.32e-4 |
| **round 4 (Anderson)** | 2.49e-5 | 6.7e-7 | **2.56e-5** |
Weighted closure residual 5.8e-6 (from 2.2e-5).

## Y budget (717: Y < 6.6e-5 on the Y₀ ≤ bY route)
disc ≈ 1.5e-5 (712; being recomputed on the round-4 orbit with NG = 16, which also settles the quadrature question)
+ gluing 2.6e-5 = **≈ 4.1e-5 < 6.6e-5.** Margin ×1.6, before W's own discretization residual, which is still unestimated.
Round 5: Anderson(2) over (W₁, W₂, g₄) (coefficients 0.089, 0.033, 0.878). It predicts only 5.8e-6 → 4.9e-6 weighted, so the closure loop
is close to its noise floor (the W solver/street tolerances). It is running, mainly to confirm.
