# 752 — Transient profile of the deflated extended map: peak ≈ 340 at k ≈ 4, then decay ≈ 0.72/period

Norm as 750 last row (enstrophy + 0.1·energy on Y, z0 × 0.25, F × 0.05, GK × 2.6e-4). Power iteration on Mᵀ M,
M = D (QE)^k D⁻¹ (`nkwpow.py`, KK=k). Lower bounds; successive iterates shown.

| k | iterates of ‖D(QE)^k D⁻¹‖ | estimate |
|---|---|---|
| 2 | 1.00 → 246 | ≥ 246 (2 iterations only) |
| 4 | 0.30 → 284 → 340 | ≥ 340 |
| 8 | 0.08 → 88.8 → 91.4 | ≈ 91 (converging) |

Readings.
1. The worst-case transient peaks between k = 2 and 8, near k ≈ 4, at a few hundred. By k = 8 it is falling.
2. Worst-case decay 4 → 8: (91/340)^{1/4} = 0.72 per period, faster than the generic 0.81 of 749 (the worst
   direction lives in the amplifying shear-layer modes, which are also the ones that leave fastest).
3. Contraction horizon: ‖(QE)^K‖ < 1 needs K ≈ 4 + ln 340 / ln(1/0.72) ≈ 22 at the measured worst-case rate,
   or ≈ 32 if one uses the slower generic 0.81 as a safe rate. Take K = 32 for planning.

Cost, fixed. Per Neumann apply to 1e-3: ≈ 32 (to enter the contracting regime) + 33 (convergence at 0.81) ≈ 65
period maps. That matches 751's ≈ 60 and confirms ≈ 120 CPU-h for the whole matrix-free NK, ≈ 15× under the
1.8e3 CPU-h dense route. The certified Z₁ itself then comes from one Lanczos estimate of ‖(QE)^K‖ at K = 32
(≈ 30 × 64 matvecs ≈ 40 CPU-h, inside the 120).

Remaining lever: deflating the 0.6–0.81 band (one extra Arnoldi pass) would cut the second term from 33 to ≈ 14
and K from ≈ 32 to ≈ 15–22, bringing the total to ≈ 60 CPU-h.
