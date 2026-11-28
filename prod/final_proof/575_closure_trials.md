# 575 — Closure trials against the phase mode (R48M176, RO=48). Circ is excellent at short times (2.8e-3 at t=0.5); its defect is born at the cut and grows. The data-driven closures are not yet better.

## Short window (t = 0.5, 5 steps), defect on r<10 / 20 / 30 / 40 / 48
| closure | defect | μ (r<20) |
|---|---|---|
| old (integ6c) | 0.037 / 0.023 / 0.022 / 0.038 / 0.117 | 0.998 |
| **circ** (m=0 ψ_r(R)=0, m≥1 ψ(R)=0) | **0.0028 / 0.0026 / 0.0039 / 0.0086** / 0.181 | 0.9997 |
| dtn1 (m≥1 Laplace DtN, which overwrites v's ψ(R)) | 0.30 / 0.36 / 0.47 / 0.68 / 1.97 | |
| FREE0 (m=0 fully free + Oseen row B) | blows up (13.7) | |

Circ over time, on r<10: **0.0028 (t=0.5) → 0.024 (t=2) → 0.248 (T/2)**. The r<48 defect is 0.18 from the start, so the error is generated at the cut and propagates inward. That matches 571 at RO=60.

## T/2 trials (phase mode; the strip is initialised with ∂_t ω_W)
| model | defect r<10 |
|---|---|
| old | 0.057 |
| circ | 0.248 |
| dtn1 + Oseen row B + ABC (574) | 0.101 |
| + row-B data from the strip ζ trace (BBC) | 0.089 |
| circ + ABC, ψ(R) = BS(disc ω) + BS(strip ζ) (Picard converges to 8e-6) | 0.375 |
| same + GBC m=0 from strip circulation | 0.905 |

## What the checks show
- **W matches the orbit in the overlap.** At x = 37–47, ∂_t ω_W agrees with the disc's ∂_t ω to ~1%, with no time shift (chk.py).
- **The BS identity for ψ(R) closes only partly.** For the phase mode, BS(disc) + BS(strip, x ≤ 200, |y| ≤ 12) gives ψ_1(R) = 0.0056 against the true 0.0034. The error is 65% for m=1 and 8% for m=5: the m=1 weight (R/r′) still reaches the far wake beyond x = 200, so the far-wake induced field matters at m=1.
- **Strip circulation is not the exterior circulation.** The strip holds 0.43 while the disc Γ ≈ 0, so the compensating vorticity is outside the strip (lateral or far). Feeding Γ_out from the strip alone is wrong, which accounts for the 0.905 row.

## Status
The disc is right. The phase mode fails only through the cut. Every data-driven closure needs the full exterior: the far wake out to x ~ 10³ for m=1, and the lateral region. The current strip (36<x<200, |y|<12) is too small for the ψ(R) feedback.

The options are:
- (i) a far-wake asymptotic (Oseen/W) induced-field correction for the low m;
- (ii) a wider and longer strip;
- (iii) circ on short windows, chained with exact restarts.

Option (iii) is not available, because the defect is local in time but cumulative.
