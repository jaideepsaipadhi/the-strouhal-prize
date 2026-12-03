# 731 — 636's window constants at x ≥ 100 (owed item (iv)): the transit bound becomes 289, the k=1 total 356 (margin 1.15). Moving the strip/exterior cut to x = 200 restores margin 1.64.

## Window constants with the real deficit near the cut
636 used d = 0.039, valid at x ≥ 2600. Near the cut the centerline deficit is δ(x) ≈ 1.68/√x: 0.168 at 100, 0.14 at 200, 0.07 at 800
(from the WB base, /tmp/gprod.py).
The domination factor for a source at x′ is c(x′) = (1 + ε)/(1 − δ(x′)). Along the path, the averaged delay rate is at most the upstream
δ. The error ε has three parts:
- frozen variance σ_t/t*, with t* = x/(1−δ) and σ_t = √(2νt*)/(1−δ);
- quadratic phase kΩ·½·δ′·σ_t², with δ′ = δ/2x;
- the K = 3 window tail e^{−4.5}, taken as relative, which is conservative.
Values: c(100) = 1.255, c(200) = 1.173, c(1000) = 1.078, c(2600) = 1.052 (636/646 used 1.064 there).

## Schur test with c (schurC.py: 646's grid and sample points plus near-cut points; W-L², power test functions)
| domain start | α = 0 | −0.25 | −0.5 | ⇒ ‖A_tr⁻¹‖_W ≤ |
|---|---|---|---|---|
| x ≥ 100 | 291.1 | 288.6 | 289.5 | **289** (646: 242) |
| x ≥ 200 | 255.8 | 257.6 | 261.8 | **256** |
Unweighted (L¹ column sums): ≤ 170.2·c(x₀) = 213.6 / 199.6, replacing 181.

## Propagated through 729–730 (same formulas; numbers by direct evaluation)
| cut | grid ‖𝓛_h⁻¹‖ | D_x^W | D_y^W (dy .75 / .5) | production | k=1 total | per period | margin vs 25 |
|---|---|---|---|---|---|---|---|
| x = 100 | 158.2 | 94.6 | 50.5 / 22.5 | 53 / 44 | **356 / 320** | 21.7 / 19.5 | **1.15 / 1.28** |
| x = 200 | 149.6 (estimate, prodT) | 42.8 | 34.0 / 15.1 | 23 / 20 | **250 / 228** | 15.3 / 13.9 | **1.64 / 1.80** |
For reference, re-evaluating 730's inputs (242, 181) with the same code gives 312, matching 730's 306 to rounding.
At x ≥ 200, a_h = 0.368 (it was 0.618 at x ≥ 100). The weight slope w = 1/(2(1+x)) halves, so the outer factors drop from 2.51·1.83 to
1.67·1.42.

## Consequence
With the cut at x = 100, all four of 646's owed items are now done at the order-bound level, and the margin is only 1.15. The weakest
link is the near-cut region 100 ≤ x ≤ 200, through three effects: the 1/(1−δ) Jacobian of the delayed transit, the weight slope, and the
production coefficient (|∇Ω_W| is 1.15e-2 at 100 and 7e-3 at 200).
**Recommendation: move the strip/exterior cut to x = 200.** That gives margin 1.64 (1.8 with a dy = 0.5 certificate).
What it costs:
- the strip grows from 36–100 to 36–200 (≈2.6× cells, about 9 s → 23 s per column on the strip);
- the W strip residual on 100–200 joins Y, but the far-residual piece moves out. Y is at 5.5e-5 against 6.6e-5, so the 100–200 strip
  residual must be measured (723's method) before adopting this;
- the certificate must be run at R0 = 200 (estimate 149.6).
