# 719 — Disc Y on the round-4 orbit (NG = 16): 1.52e-5, quadrature converged. Total Y ≈ 4.1e-5 < 6.6e-5

yest48.py on /tmp/R48M176d/orbit.npz with closure g₄ (gAA4), NG = 16, NTH 1024, KTW, CIEXACT:
| piece | NG 6 (old orbit) | NG 10 (old) | **NG 16 (round-4 orbit)** |
|---|---|---|---|
| radial (in-band) | 1.65e-6 | 3.17e-6 | **3.12e-6** (converged) |
| m-tail | 2.98e-6 | 2.99e-6 | 3.00e-6 |
| k-tail, |m| ≥ 3 | 8.93e-6 | 8.91e-6 | 8.88e-6 |
| k-tail, |m| ≤ 2 (Green dual) | 2.2e-7 | 2.3e-7 | 1.6e-7 |
| **disc total** | 1.38e-5 | 1.53e-5 | **1.52e-5** |
The closure iteration did not change the disc residual. The K = 10 time-harmonic tail dominates.

**Y ≈ 1.52e-5 (disc) + 2.56e-5 (gluing, 718) = 4.1e-5 < 6.6e-5 (717 budget, Y₀ ≤ bY route).** Margin ×1.6.
Round 5 (Anderson(2), predicted 5.8e-6 → 4.9e-6 weighted closure residual) was dropped: its Newton was OOM-killed running alongside
yest48, and the predicted gain is small.

Open in Y: (1) W's own discretization residual (far field, weighted norm): unestimated, and the only piece left that could break the margin;
(2) exact d_rr instead of FD in fields_at; (3) outward rounding; (4) the gluing bound's omitted wake-sector commutator/production terms.
Raising K (time harmonics) is the lever if margin is needed: the k-tail is 60% of the disc part.
