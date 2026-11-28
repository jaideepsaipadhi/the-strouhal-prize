# 579 — Coupled disc+strip on the p=10 basis: the exterior quadrature is fixed and each piece is accurate separately, but the coupled loop still ends at a 6.6% defect (exact nesting: 0.47%)

## Fixes
- **Cut-cell quadrature of ψ_ind.** The sharp mask r>R on the strip grid gave an O(h) deficit that was roughly uniform in m (≈3%). It is now a fractional weight clip((r−R)/h + ½, 0, 1).
- **Strip length.** x1 = 400 instead of 200 adds the m=1 far wake. Widening to |y|≤24/32 does nothing.
- Result at t=0: q₁ = −0.1101 against the exact −0.1102 (qcheck.py). With h=0.5 and fractional weights it is still −0.1081.
- **Row-B data from the strip (BBC) is noise.** The finite-difference ω_r on the strip ring is 60× the exact |g| (6e-3 vs 1e-4).

## Pieces in isolation
- Strip driven by the exact disc states (stest.py): the exterior ∂_t ω_W is reproduced to 0.5% at t=0.5, and q to 0.5%.
- Disc driven by the exact Q (nest): the velocity defect is 0.47% at T/2. But the coefficient error is 8% at t=0.5, and ψ(R) itself is 24% off (0.00328 vs 0.00430). The Robin data fixes R ψ_r + mψ only; ψ(R) and ψ_r(R) separately carry the error of the last element.
- Strip driven by the nested disc (stest2.py): q is 1.3% off at t=0.5. This holds whether the disc's exterior potential comes from ψ(R) − ψ_ind or from BS(disc ω) (EXTBS); the result is the same.

## Coupled (couple_abc, x1=400, frac weights, 4 sweeps, converged to 3e-3)
| variant | defect r<10 / 20 / 48 | μ |
|---|---|---|
| old weights, x1=200, BB (p=10) | 0.090 / 0.069 / 0.133 | 1.0010 |
| frac + x1=400 + BB | 0.066 / 0.046 / 0.087 | 1.0003 |
| frac + x1=400, no BB | 0.077 / 0.056 / 0.094 | 1.0006 |

The Q tables exact at t=0, but by t=0.5 the coupled q₁ is −0.106 against the exact −0.090. The coupled loop drifts much faster than the one-way errors (1–2%) predict.

## Reading
The coupled fixed point is not the exact one, although every one-way map is accurate to 0.5–2%. The loop gain must be close to 1 on some component, so small one-way errors amplify. The best candidate is the region near R, where the disc's last element and the strip's cut cells overlap: an overlap mismatch δ is re-injected each step. 

Next: measure the loop gain directly. Perturb Q, apply disc then strip, and compare the response with the input.
- If the gain is ~1, the overlap/interface needs a proper Schwarz-type treatment (wider overlap, or a damped or relaxed exchange).
- If the gain is small, the drift is a bug in the time indexing of the exchange.
