# 703 — The temporal defect is >99.9% stiff. Resolvent split + integration by parts; the slow part is ~1e-7

disc_filt: g = R_τ d := (M + τνA)⁻¹M d (the stepper's own implicit solve, zero data). Lobatto 5, K = 7, H = 0.1, smooth start.
| t | ‖d‖_{V′} | ‖g_{.25}‖_{V′} | ‖g_{.25}‖_E | ‖g_1‖_{V′} | ‖g_1‖_E | (relative to ‖p‖_E, off-node max) |
|---|---|---|---|---|---|---|
| 0.8 | 2.0e-4 | 8.9e-8 | 6.5e-6 | 8.7e-8 | 1.6e-6 | |
| 1.6 | 4.9e-4 | 1.8e-7 | 1.5e-5 | 1.1e-7 | 3.6e-6 | |
| 3.0 | 5.8e-4 | 1.4e-7 | 1.6e-5 | 6.0e-8 | 4.1e-6 | |
The part of the defect with νκ ≲ 1/τ is ~3000× smaller than the whole. Order reduction lives entirely in the stiff modes.

## Exact identity for the stiff part
(I − R_τ)d = τ L g with L = −M⁻¹νA (the stepper's implicit operator), g = R_τ d. Write L = A(s) − B(s), with A the full
linearised operator and B its explicit part (advection and production). Since U(T,s)A(s) = −∂_s U(T,s):
  ∫₀^T U(T,s)(I − R_τ)d ds = τ[ U(T,0)g(0) − g(T) + ∫₀^T U(T,s)(ġ − B g) ds ].
So the stiff part costs only τ times quantities in g, which is smooth and small, and no M₀ hits the raw stiff defect.
Error budget per column (relative, M₀ = 3e7, T = 16.4):
- slow: M₀·T·‖g‖_{V′} ≈ 5e8·1.4e-7 ≈ 70;
- boundary terms: τ(M₀ + 1)‖g‖_E ≈ 0.25·3e7·1.6e-5 ≈ 120 (τ = 1: 3e7·4e-6 ≈ 120);
- ∫U(ġ − Bg): same order as the boundary terms.
That is still O(10²) with the crude M₀, but now **everything left is a smooth, slow quantity**. One level of defect correction
on the slow part (re-solve the error equation driven by g-terms) multiplies it by the slow contraction
M_true·T·η_slow ≈ 100·16·1e-7 ≈ 2e-4, which gives ~2e-2 after one level and ~4e-6 after two.
**Two levels, i.e. ~2–3× column cost (not 25–30×)**, provided the second-level defect splits the same way (to check).

Open checks:
1. ġ and Bg in V′ (expected the same size as g in E).
2. The same split on a column computed with production SDC (M = 3), and on the full coupled map with tables (the ABC data
   enter the boundary rows, which are stiff themselves).
3. The bound ‖U(T,0)‖ ≤ M₀ is used on g(0) only, at one instant: fine.
