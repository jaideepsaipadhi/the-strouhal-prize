# 805 — Six singular directions: α_r ≈ 0.03, α₂ ≈ 9.6 and still growing slowly; the budget sits at the threshold

GKL step 8 (gkl.npz): σ = 665.8, **327.5 (new)**, 282.5, 152.0, 88.7, 38.6; β₈ = 15.8 ⇒ σ₇ ≈ 15–25.
(Note: the step-5 "v₂ … v₄" of 802 are now v₃ … v₅.)

Residual alignment (rv*.py, ‖r‖_D = 1.26e-2), σᵢ|vᵢ·r|/‖r‖: 0.018, 0.015, 0.0074, 0.019, 0.0057, 0.0017 ⇒ α_r = 0.032.

Quadratic, new directions (σ-weighted ratio; z2post_all):
| direction | v₂ (327.5) | v₆ (38.6) | combined with 802's four |
|---|---|---|---|
| band 0.585 | 3.55 | 1.76 | **9.57** |
| band 0.571 | 0.23 | 1.56 | 7.29 |
| band 0.721 | 0.08 | 0.84 | 5.96 |
| E 1.000 | 1.30 | 0.35 | 5.60 |
| band 0.777 | 2.54 | 1.85 | 5.56 |
Growth per added direction is now ~10 % (8.71 → 9.57 for two more), so α₂(k≈12) ≈ 10.5–12 is a fair estimate.

Budget (803 accounting, Y₀ = 4.1e-5, Z₂⁰ = 47, p = 2.4, deflated Y-term ≈ 1):
  2·(3 + 0.03 + 1)·Y₀ · (3 + α₂ + 2.4)·Z₂⁰ = 0.25 (α₂ = 10.5) … 0.27 (α₂ = 12)   vs (1 − Z₁)² = 0.28 at Z₁ = 0.47.
**Closes on estimates, margin 1.04–1.12.** Not a margin a certified computation can rely on: the sampled sup
for α₂, the σ₁₁ ≈ 3 extrapolation, and the 47 itself (a sampled sup) each carry more than 10 %.

What would give real margin, cheapest first:
1. Gluing floor 2.56e-5 → ~1e-5 by tightening the W solver/street tolerances (718 says the closure is at that
   noise floor): Y₀ 4.1e-5 → 2.5e-5, margin ×1.6.
2. Z₁ smaller than 0.47: it is now O(deflated-block) + 3·ε_rest (804); if ε_rest ≈ 0.02, Z₁ ≈ 0.1 and
   (1−Z₁)² = 0.81 — margin ×3. This needs ε_rest measured.
3. A better σ-weighting: the split bound uses σ_{k+1} on everything; a graded split (weights per σ-band) can only help.
Item 2 is the biggest lever and mostly bookkeeping on the deflated block.
