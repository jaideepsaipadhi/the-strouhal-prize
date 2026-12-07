# 799 — α₂ measured: the quadratic term barely sees the amplified direction (b-factor 600 → ≤ 5)

Setup: v₁ = top right singular vector of A on the exact complement (balanced weights, β=0.1; one power step, σ₁/σ₂ ≈ 50),
σ₁ = 600. For each direction x, D²[x,x] via the source −(u_x·∇ω_x) along the linear trajectory (791 convention:
unpropagated coefficient increment for ‖D²‖, adjoint-propagated for v₁·D²), and v₁·D²[x,x] through the adjoint
trajectory of w = Dᵀv₁ (z2v1.py, z2v1post.py). Ratio = σ₁|v₁·D²[x,x]| / ‖D²[x,x]‖_D (independent of the scale of x).

| direction | ‖D²‖_D | σ₁|v₁·D²| | ratio |
|---|---|---|---|
| E 0.524+1.592i | 0.29 | 0.24 | 0.83 |
| E 1.000 (phase) | 2.15 | 10.2 | 4.76 |
| E −0.738+0.625i | 0.84 | 0.76 | 0.91 |
| E 0.176−0.866i | 1.44 | 2.58 | 1.80 |
| E 0.584−0.569i | 12.7 | 14.5 | 1.14 |
| E 0.792+0.099i | 7.84 | 28.2 | 3.60 |
| band 0.787 / 0.777 / 0.773 | 1.02 / 0.68 / 0.68 | 0.19 / 1.95 / 1.74 | 0.19 / 2.88 / 2.55 |
| band 0.721 / 0.609 / 0.585 / 0.571 | 5.06 / 0.52 / 1.00 / 1.57 | 20.3 / 0.75 / 4.0 / 7.6 | 4.01 / 1.43 / 4.04 / 4.82 |
| v₁ itself | 0.80 | 0.31 | 0.38 |
(The real modes 0.994…0.808 are Im(m=0)/frozen-row null directions, D² ≈ 1e-20, excluded.)

Largest physical ratio 4.8; the largest absolute σ₁|v₁·D²| (28.2, mode 0.792) is 3.6× its own ‖D²‖ and below
the largest ‖D²‖ (12.7) × 2.3. So in the split bound of doc 798, α₂ ≈ 5 instead of the factored b = 600:
  Z₂_A ≤ (σ_{k+1} + α₂)·Z₂ ≈ (3 + 5)·Z₂ ≈ 8·Z₂.
Caveats: sampled directions, not a certified sup (Lanczos on the Hessian of v₁·E still pending); σ₂…σ₄ add their
own (σᵢ ≈ 8–12) terms, plausibly +1–3; 791 propagation convention.

Budget now: (σ₅ + α_r)(σ₅ + α₂) < 29.8 with σ₅ + α₂ ≈ 8 ⇒ need σ₅ + α_r ≲ 3.7, i.e.
α_r = σ₁|v₁ᵀr|/‖r‖ ≲ 0.7 ⇒ relative alignment |v₁ᵀr|/‖r‖ ≲ 1.2e-3 (plus the σ₂..σ₄ analogues).
That single number — the residual's overlap with the large-scale amplified direction — now decides closure.
