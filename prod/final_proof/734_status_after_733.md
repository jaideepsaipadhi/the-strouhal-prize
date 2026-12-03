# 734 — Last small Y items, and consolidated status after 727–733

## d_rr in yest48's fields_at (719 open item 2): closed
Z_rr is a central difference of the sampled Z_r at r ± e, e = 1e-4·max(1,r), in a piecewise-polynomial basis. It is exact up to
truncation as long as r ± e stays inside one element.
The orbit basis has 22 elements, h from 0.45 to 3.0. With NG = 16 Gauss nodes, the smallest distance from a node to its element edge is
3.31·e, so no stencil straddles a kink (checked over all nodes).
Inside an element: truncation ≤ (e²/6)·sup|∂_r⁴Z| and round-off ≈ 2.2e-16·|Z_r|/e ≲ 5e-14·|Z_r|. With e ≤ 4.8e-3 and polynomial degree
≤ 10 on h ≥ 0.45 (inverse inequality, a factor (2p²/h)² ≈ 2e5 per two derivatives), the relative error of ν∇²Ω is ≲ 1e-5·4.6e-6.
That is a negligible part of the 1.5e-5 disc residual.

## Outward rounding (719 item 3): negligible, formal wrap deferred
The Y estimators are sums of ~1e7 products in double precision; the rounding is ≤ 1e7·2.2e-16 ≈ 2e-9 relative. At the prize-grade stage,
an interval wrap of the final sums (not the whole pipeline) suffices, because every estimator is an L² norm of explicitly evaluated
fields.

## Consolidated status (replaces 725's table where newer)
| item | status | doc |
|---|---|---|
| Y (disc 1.52e-5 + gluing 2.58e-5 + strip 48–150 1.24e-5 + far ≲0.5e-5) | **5.8e-5 < 6.6e-5** (margin 1.13) | 719, 733, 732, 724 |
| exterior k=1 continuum bound at cut 150 | **≈ 273, 16.7/period vs ~25** (margin 1.50); certificate 156.6 | 729–732 |
| 646 owed (i) commutators, (ii) y-weight, (iii) production, (iv) window constants | closed (order bounds; interval versions routine) | 726, 729, 730, 731 |
| PH Biot–Savart long-wave defect | found and fixed (physical ψ); numerically harmless | 730 |
| discrete adjoint: disc step, strip step, glue, M0, Ψ\* | **built and validated** (dot tests 1e-12 / 1e-10) | 727, 728 |
| period loop | plain Picard: ~16 periods for 1e-5; Anderson gives no gain | 728 |
| b, M_T, Z₂ (Φ\*, Γ, Γ\*), Y₀ = ‖AF‖, Z₁ tails | **need the dense forward + adjoint run** (~3e4 columns); all code paths now exist | 725 |

With this, everything not requiring the dense run is done at the order-bound level. The remaining risk sits in one place, as 725
said: the dense computation, with roughly 1.8e3 CPU-h (Ψ\* per column ≈ forward cost; the interface factorization avoids per-column
period loops).
