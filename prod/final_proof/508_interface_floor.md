# 508 — The gal↔W interface mismatch is angular truncation of the wake trace

## Coupling-loop record (Re=50, gal size 6,10,128,10,G8:2:24:3:48:4,Z8.0:96, R=100)

| orbit | g used | Ω | Cd | ‖g(W)−g‖ (used entries) |
|---|---|---|---|---|
| Lc2 | g₂ (plain Picard) | 0.3829440 | – | 5.17e-2 |
| Ls1 | g* (secant along v, μ≈+3.26) | 0.3831664 | 1.405229 | 3.04e-3 |
| Ls2 | g** (g* + complement Picard) | 0.3831508 | 1.405199 | 3.09e-3 |
| Ls3 | g*** (3-point secant) | 0.3831611 | 1.405214 | 1.51e-3 |
| Ls4 | g⁽⁴⁾ (3-point secant) | 0.3831621 | 1.405218 | 1.19e-3 |
| Ls5 | g⁽⁵⁾ (regularised 4-point Anderson) | 0.3831607 | 1.405215 | 1.47e-3 |

The plain Picard step on the complement of v flipped the sign of the mismatch,
so a second eigenvalue near −1 sits in the same k=1 row-A data. Later passes
stall at about 1.2e-3 to 1.5e-3. The four Ω values from Ls3 to Ls5 span
1.4e-6. Ω changes by 2e-3 to 7e-3 per unit change in g.

## Solver noise is ruled out

The W stopping tolerances are |dSrc| ≈ 2e-9 and street NK |F| < 1e-11.
The gal stopping tolerance is |R| ≈ 2e-6. Neither can produce a defect of 1e-3.

## Mechanism

Map the defect F = g(W) − g at g⁽⁴⁾ back to (t, θ) on r = R.

- In the wake sector (θ within about ±15° of 0) the defect is 1.2e-2, with g ≈ 13 (relative size 9e-4).
- Outside that sector it is at most 3.3e-4, and at most 1.8e-4 away from the wake.

The angular spectrum of W's trace has not decayed by the gal cutoff M=128:

| k | m=112 | m=128 |
|---|---|---|
| 0 | 1.9e-3 | 5.6e-4 |
| 1 | 5.5e-4 | 1.6e-4 |

At |m| ≤ 128 the k=0 coefficients fall by a factor of about 0.93 per unit m.
Summed geometrically past m=128, the tail is about 1.4e-2 at θ=0, which is
the observed defect. The wake half-width at x=100 is about √(4x/Re) ≈ 2.8.
That is about 1.6° of arc, so resolving it needs M of several hundred.

So the stalled mismatch comes from gal's interface basis. Gal cannot
represent W's wake trace at M=128. No choice of g removes this part, and the
loop has converged to the best g in the truncated basis. Ω stays insensitive
to this part (the 1.4e-6 spread) because it is high-m and confined to the
wake sector.

## Consequences

1. For Y, the defect is a boundary-trace residual concentrated at the wake
   crossing (sup about 1.2e-2 there, about 1.5e-4 elsewhere). It is the
   dominant interface term, not an iteration error.
2. To remove it: raise the interface angular resolution (M ≥ 256 on the
   last ring), or put the outer interface where the wake is wider relative
   to the arc. Alternatively, let W own the wake-sector trace (shift the
   matching to θ outside ±15°) and require gal to match only the smooth part.
3. Working value until then: Ω = 0.383161 ± ~2e-6, St = 0.121964,
   Cd = 1.40522 ± 1e-5.
