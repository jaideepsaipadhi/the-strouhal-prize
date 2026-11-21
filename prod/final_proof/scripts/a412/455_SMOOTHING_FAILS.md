# 455 — the smoothing constant of 454 blows up; 454's "O(nu) additive" claim is WITHDRAWN

To bound the wall-vorticity trace over a period one needs int_0^T |grad^2 v| (or B^{3/4} v) on the Q-part.
- Second-level energy (multiply by the Stokes operator): d/dt |grad v|^2 + nu |A_S v|^2 <= (2 U_inf^2/nu)|grad v|^2 + ...;
  rate 2 U^2/nu = 71 (U_inf 1.19), localised to r <= 1.5 (U ~ 0.5) still 12.5  ->  e^{200..1100} over one period.
- Analytic-semigroup Duhamel around B: advection is B^{1/2}-bounded with constant U/sqrt(nu) ~ 6; the Volterra kernel
  (t-s)^{-3/4} with coefficient 6 gives Mittag-Leffler growth ~ exp((6 Gamma(1/4))^4 t): useless.
Cause: advection is skew only in L2; at the H^1 / H^{3/2} level it is not dissipative, and the wall trace needs 3/2 derivatives.
Viscous-scale estimate: wall vorticity ~ |v| / ell^{3/2} with ell = nu/U ~ 0.03 -> J_w ~ 9.5 |v|^2 per unit time >> delta.
=> the near-wall Q-part cannot be handled by inequalities in the glue.

Revised architecture: Z1 (r <= 3..6) is NOT split into P/Q by an energy lemma; it is fully discretised and its one-period
map enclosed by validated integration.  Its discretisation tail is genuinely dissipative only where nu xi^2 > U xi + G,
i.e. xi > ~U/nu = 30 (smaller near the wall where U ~ G d): resolution ell ~ 0.03 in the outer part of Z1.
Weyl count: area(r <= 3) ~ 25 -> ~25 * 900 / (4 pi) ~ 1.8e3;  r <= 6: ~7e3 columns.  The annulus pressure and the wall
trace are then COMPUTED quantities of Z1 (no trace inequality); Z2 enters Z1 only through the finite-rank multipoles (452).
Slow-block / certified size: ~2e3 - 7e3 validated one-period integrations (vs ~830 claimed in 453-454; vs 5e5-1e6 space-time).
Still cheap relative to the space-time route; ~3-10x the previous estimate.
