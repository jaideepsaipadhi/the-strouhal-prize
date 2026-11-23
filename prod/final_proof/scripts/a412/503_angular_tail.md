# 503 — lift truncated to |m| ≤ 128: in-band Y = 8e-6 on all of r < 99; the angular tail grows like r and dominates

## Solve
The gal lift P and the fine table were truncated to |m| ≤ 128 (`/tmp/lift12p_z9_m128.npz`, `/tmp/lift12p_fine_m128.npz`). This defines a ū with no angular content beyond gal's band. Same size as 502, seeded from Lz11.
- |R| went 0.168 → 1.4e-2 → 1.2e-4 → **1.1e-6**.
- Ω = 0.38313314. Lg6 gave 0.38315842, so Ω moved 2.5e-5 relative across the whole refinement sequence.

## Estimate over the whole domain, r < 99 (503_yest_Lz12m.txt; NG 4, NTH 768, NTT 64)

| part | value |
|---|---|
| in-band radial, Galerkin orthogonality | **8.2e-6** (largest element 3.1e-6) |
| time tail, \|k\| > 10 | 6.2e-6 |
| angular tail, \|m\| > 128 | **7.7e-4** |

Angular tail per radius:

| r | 15 | 21 | 28.5 | 43.5 | 74 | 94 |
|---|---|---|---|---|---|---|
| m-tail | 1e-6 | 8e-6 | 1.6e-5 | 2.7e-5 | 9.2e-5 | 1.5e-4 |

## Reading
- Radial resolution and K are done. The in-band part (8e-6) and the time tail (6e-6) are both an order below target.
- The angular tail cannot be removed by truncating the lift. The product u·∇ω of two fields with |m| ≤ 128 reaches |m| ≤ 256, and gal has no test functions there. Its weight (r/m)² grows with r, and the wake's angular width shrinks like 1/r, so a fixed M must fail as r grows. The tail is about 1e-5 per unit r up to ~30 and about 1.5e-4 per circle near r = 94.
- This is the old fact that a polar Fourier basis is wrong for the far wake. The architecture already hands the wake beyond x ≈ X to the W / mid-zone representation (Z2/Z3, 474), which is resolved in wake coordinates. So **the gal domain for ū should end near r ≈ 30–40**, with ū beyond that taken from W, and Y beyond that measured for W. Up to r ≈ 30 the angular tail is 2e-5 and the total is about 3e-5.
- Alternatively, M(r) could grow with r: a third zone band at M = 256 beyond r ≈ 40. That costs n ≈ 1.2M, and the out-of-core PC makes it feasible but slow.

## Status of Y (float)
- r < 30: in-band ≈ 6e-6, time tail ≈ 6e-6, angular tail ≈ 2e-5, **total ≈ 3e-5**.
- r > 30: dominated by the angular tail. This must go to W (architectural) or to a larger M (cost).
