# 796 — b is set by one-period transient growth; norm tuning cannot bring it under the budget

All on the exact spectral complement (795 projector, RANGEQ), balanced record weights.

What the large-gain direction is NOT:
- not GK/Kelvin feedback (NOGK=1: gain unchanged, 156);
- not downstream convective growth in the strip (radial decaying Y weight α=−0.1, strip weight e^{−0.1(x−36)}:
  Y→Y drops 76→17 but total stays 134–176; power estimate at those weights still reaches |y|=661 by k=5);
- not one azimuthal mode (m=0: 150, m=1: 123, m=2–4: 239, m≥5: 74 single-step gains).

What it IS: near-irrotational (vorticity-light, energy-heavy) Y content. Raising the energy weight β in the Y Gram:
| β | single-step gain of maximiser | Y→Y |
|---|---|---|
| 0.1 | 156 | 76 |
| 1 | 68 | 36 |
| 10 | 28 | 20 |
| 100 | 18.5 | 17.5 |
| 1000 | 17.3 | 17.2 |
Saturates at ≈17 in kinetic energy per period: genuine one-period energy transient growth of the wake.

b at β=100 (energy-dominant): first forward Neumann solve already **‖(I−M)⁻¹x‖ = 123**.
Summary of b lower bounds: 383–604 (β=0.1), 123 (β=100). Budget needs b < 29.8 at (Y₀, Z₂, Z₁) = (4e-5, 118, 0.47).

Consequence: with the current Y₀ (dominated by the discretisation residual of the W strip, docs 720–724, not by
Newton tolerance) the NK inequality fails by ≥4× even in the best norm found, before re-measuring Y₀, Z₂ in it.
Levers, in order of realism:
1. Y₀ down ≥5–20× (strip resolution / far-field cut — 721 shows ~1e-5–4e-5 vorticity residuals are truncation).
2. Adapted (Lyapunov) norm ‖x‖_K = max_k ρ^{-k}‖M^k x‖ makes b ≤ 1/(1−ρ) ≈ 7 but moves the transient factor into
   Y₀_K and Z₂_K; wins only if the residual and the quadratic term avoid the growing directions — measurable cheaply
   for Y₀ (K applies of M to r).
