# 751 — Correction to 750: the transient is not confined to the m=0 edge channel

Test (`nkwpow.py`, COMP=1): same norm as 750's last row (enstrophy + 0.1·energy on Y, z0 × 0.25, F × 0.05,
GK × 2.6e-4), with real m=0 of Y, F and GK zeroed on input and output. After 2 power iterations:
‖(QE)²‖ on the complement ≥ **103** (output Y 97, Qtab 33). The top vector spreads over m = 1…6 (shares 0.34, 0.34,
0.31, 0.27, 0.21, 0.18), not one channel. So 750's block-elimination fix would only remove a factor ~2.4 (246 → 103).

What the number is. The disc alone already has one-period enstrophy gain m̃ = 8.24 (740), so ~68 over two periods
from the disc's own non-normality (shear-layer amplification of low-m perturbations). The coupled 103 is that times
~1.5 from the tables. This is physical transient growth, not a coordinate effect: no norm built from natural
physical weights removes it.

Consequence for cost (honest). The deflated series still converges, since the deflated spectral radius is ≈ 0.81
(749). But a certified Z₁ needs ‖(QE)^K‖ < 1, and with a two-period transient of a few hundred that means
K ≈ 2 + ln(250)/ln(1/0.81) ≈ 28 periods before the adapted norm contracts. Per Neumann apply to 1e-3 that is
≈ 28 + 33 ≈ 60 period maps instead of ≈ 33. Total ≈ 2× the 749 figure, ≈ 120 CPU-h: still ≈ 15× under the
1.8e3 CPU-h dense route. The transient peak k* and its height still need measuring (the power iteration only gives
lower bounds at k = 2).

Next: power iteration on (QE)^k for k = 4, 8 in the same norm, to locate the peak of the transient and fix K.
