# 801 — Top singular values of A on the exact complement: the tail decays geometrically, not after one mode

Golub–Kahan–Lanczos on A = (I−M)⁻¹ restricted to range(Q) (orthogonal projector Pp, balanced weights, β = 0.1;
Neumann tol 4e-3; gkl.py, checkpoint /tmp/gkl.npz, ~55 min per step). Ritz singular values:
| step | σ̃₁ | σ̃₂ | σ̃₃ | σ̃₄ |
|---|---|---|---|---|
| 2 | 665.6 | | | |
| 3 | 665.8 | 248.8 | | |
| 4 | 665.8 | 281.9 | 132.4 | |
| 5 | 665.8 | 282.5 | 152.1 | 87.6 |
β₅ = 50 ⇒ σ₅ ≈ 40–50 (not yet converged; σ₂ ≈ 283, σ₃ ≈ 152 still drifting up slowly).

This corrects 798's table (old, wrongly-deflated runs showed σ₂ ≈ 8–20). The decay is roughly geometric,
σ_k ≈ 666·0.55^{k−1}, so σ_{k+1} ≲ 3 needs k ≈ 9–10.

Consequence for the split bound (798): with k ≈ 10,
  α_r = (Σ σᵢ²(vᵢ·r)²)^{1/2}/‖r‖ stays ≪ 1 if every vᵢ is as orthogonal to r as v₁ is (5e-5) — plausible, same
  scale-separation argument;
  α₂ = sup_h (Σ σᵢ²(vᵢ·D²[h,h])²)^{1/2}/‖D²‖ — if each direction contributes ratio ≈ 2–5 as v₁ does (799),
  the sum is ≈ 7–15, giving (3 + 0.05)(3 + α₂) ≈ 30–55 vs 29.8. Marginal to ~2× short.

So the residual side is very likely fine; the quadratic side decides, and it now needs the per-direction
ratios for v₂…v₁₀ (each a 22-direction z2v1 run, ~1 h) plus a certified sup. Lanczos continues (resumable).
