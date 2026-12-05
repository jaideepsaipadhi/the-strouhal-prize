# 759 — Sources of 758's 2–4 % base residual: interpolation roughness, not physics

Script `scripts/a412/rbtest.py`. Same residual R_B = ∂_t w̄ + ∇·(U w̄) − νΔw̄ on 48 < r, x < 66, |y| < 11, t = 0,
relative to ‖∂_t w̄‖, for variants of the strip base.

| harmonic velocities | phase | ‖R_B‖/‖∂_t w̄‖ |
|---|---|---|
| Biot–Savart, strip only (production) | dispersion fit | 0.0265 |
| from W's ψ_k (ps1..6) | dispersion fit | 0.0206 |
| from W's ψ_k | W's Phi1 | 0.0206 |
| Biot–Savart | W's Phi1 | 0.0265 |

Split of the ψ-velocity variant:

| h | ‖∂_t w̄ + ∇·(U w̄)‖ | ‖νΔw̄‖ | ‖R_B‖ |
|---|---|---|---|
| 0.25 | 0.0391 | 0.0430 | 0.0206 |
| 0.125 | 0.0396 | 0.0496 | 0.0324 |

Readings.
1. The phase source is irrelevant (consistent with 757). Strip-only Biot–Savart for the harmonic velocities costs
   ≈ 0.6 % of the 2.65 %. That is suspect (a) of 758, a real but minor defect.
2. The transport part ∂_t w̄ + ∇·(U w̄) is stable under refinement (3.9–4.0 %, balanced by the viscous term). The
   viscous term grows as h halves (4.3 → 5.0 %), and the residual grows with it (2.1 → 3.2 %). That is the signature
   of piecewise-linear interpolation of W in (log x, η): its second derivatives are grid noise that does not
   converge. So most of the 2–4 % is not a residual of W but of how the strip model samples W. That is consistent
   with W's certified H⁻¹ residual of 1.16e-5, since H⁻¹ is blind to that high-frequency noise.
3. For the operator E this still matters at first order. The linearization uses the base through U, V and ∇w̄
   (`wbgrad`), and the linear interpolation makes ∇w̄ piecewise constant with O(h_W) jumps on W's mesh.

Fix (cheap, no new physics). Evaluate W in the strip with a smooth interpolant: cubic or spectral in (log x, η),
using W's own element structure (EMAP, first/last, XE) rather than scattered linear Delaunay. Take harmonic
velocities from ps_k. Then re-measure R_B (target: ≲ 1e-3 and converging in h) and rerun 755's test for μ = 1. If
the shift mode then appears, the 756–757 bordering applies directly and E becomes the derivative at the certified
base.
