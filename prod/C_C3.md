# C3: phi-strip residual under the sine wake map (Route B, Re=50)
Status: ESTIMATE (model and indicative numbers). This is not a rigorous bound. The rigorous number is the Wiener coefficient sum of F~(xbar) after C2 (C1a code).
Code: spec_c3_strip.py, spec_c3_scan.py. Both are tiny, under 10 s CPU each.

## Derivation
Far-wake vorticity is modelled as om ~ A(r) exp(-th^2/(2 s^2)), with s = sqrt(2 nu/r) (Oseen wake). Under th = phi - a sin phi with a = 1 - delta, near the axis th = delta*phi + phi^3/6 + ...
- The effective angular width w(xi) solves delta*w + w^3/6 = s.
- f(phi) is entire, so coefficients decay super-geometrically at a rate of about exp(-c (m w)^p), with p = 2 in the linear regime (delta >> s^{2/3}) and p = 6/5 in the cubic regime.
- The residual carries nu m^2 (om row) plus U m (advection), so the tail measure is T(M) = 2 * sum_{m>M} (1 + nu m^2) |c_m|, at unit amplitude.
- The worst point is always xi = ln R (r = 100), where s = 0.028.
- Smaller delta does NOT help. In the cubic regime the phi-profile is flat-topped (exp(-phi^6/72 s^2)), which has more high-m content. Larger far-field delta helps.

## Numbers at r=100 (unit amplitude, T at Nphi = 96 / 128 / 160 on the full circle)
| delta  | Nphi=96 | Nphi=128 | Nphi=160 |
|--------|---------|----------|----------|
| 0.025 (current) | 1.3e-4 | 1.6e-6 | <=6e-8 (FFT floor) |
| 0.063  | 2.5e-5 | 2.1e-7 | floor |
| 0.10   | 8.0e-6 | 1.1e-7 | floor |

At r <= 10 every choice is below 1.5e-8 at Nphi=96. The FFT noise floor with the m^2 weight is about 3e-8 to 6e-8.

The far-wake amplitude from the FD orbit is max|om_0| of about 0.09 at r=100. This is indicative only: that orbit has Nt=32 with constant a=0.9 and is under-resolved, and its spectrum is flat at m of 12 to 15. Harmonics k>=1 are at or below 1e-6 at r=100.

Amplitude-scaled estimates:
- Current parameters (delta_min = 0.025, Nphi=96): about 1.2e-5. This is consistent with, and worse than, the quoted 6e-6. The marginal status is confirmed.
- Nphi=96 with delta_min = 0.1: about 7e-7. It meets the 1e-6 target but has no safety factor.
- Nphi=128 with delta_min >= 0.06: about 2e-8. That is more than 1.5 decades under 1e-6.

## RECOMMENDATION (C2 must use)
- **delta(xi) = 0.25 exp(-0.3 xi)**, taken as its degree-4 polynomial fit on [0, ln 100]: delta(xi) = 0.249979 - 0.0748509 xi + 0.0110119 xi^2 - 0.000977191 xi^3 + 0.0000432225 xi^4. The least-squares fit's max deviation is 2.1e-5, and min delta = 0.0628 > 0. The map is exactly polynomial, as the C1 design requires.
- **Nphi = 128 on the full circle (64 per parity in Fix(S))**, K = 8 unchanged.
- The Z-bound finite part already assumed 128 (ROUTE_B_RESIDUAL §82), so this adds no new certificate cost. The x-bar unknowns grow by 4/3 relative to 96.
- Fallback if the cost is prohibitive: Nphi = 96 with delta_min >= 0.1 (for example 0.25 exp(-0.2 xi)). This gives about 7e-7, which is marginal against the 1e-6 target. Not recommended.
- Weighting: the Y-norm is fixed (ASM_YNORM). Re-weighting to hide the tail is not legitimate and is not proposed.

## Open issues
1. The Gaussian wake model ignores the near-body shedding structure. At r <= 10 the margin is 3 or more decades, so this is low risk.
2. The conversion to the actual Y-weights (hat W^4 with r^2-scaled rows, Theta^3 <= 8 multiplier) is not applied here. The 8x from Theta^3 is at most one decade of the margin. C1a's Wiener-sum code gives the definitive number.
3. The FD orbit cannot validate the decay rate (Nt=32, a const). Validation is the post-C2 per-xi tail diagnostic below.

## PROPOSED check (bundle into C2 morning run; not run)
After the C2 Newton converges, print max_xi of sum_{|m|>=56} (1+nu m^2) |c_m(om_k)| for each k.
- PASS: every value <= 1e-8 relative to max|om_k|, and the C1a Wiener sum ||F(xbar)||_Y <= 1e-6.
- FAIL: raise Nphi to 160.

## Referee (C3)
- Reran spec_c3_scan.py / spec_c3_strip.py (<1 s CPU): builder's tables reproduce. Checked: s=sqrt(2nu/r), theta ~ delta*phi + (1-delta)phi^3/6, delta polynomial (max dev 2.1e-5, min 0.06282 > 0).
- PATCH (numbers): the scripts sum only m>0. The Wiener norm needs both +m and -m, so the tails are 2x. An independent 8192-pt FFT gives r=100, delta=0.0628: Nphi=96 3.6e-5, Nphi=128 3.3e-7 (not 2.1e-7); delta=0.025: 1.35e-4 / 1.8e-6. The recommendation is unchanged (delta(xi)=0.25e^{-0.3xi} poly fit, Nphi=128). The margin under 1e-6 is about 0.5 decade, NOT 1.5. Open issue 2 (Y-norm weights, Theta_phi^3 <= 8) could use all of it. So the morning PASS criterion ||F||_Y <= 1e-6 from C1a is binding. The Nphi=160 fallback (~6e-8 two-sided x2) stays.
- Note: the |m|>=56 check measures the last 8 retained modes (a decay proxy), not the true truncation tail. The true tail is taken from the C1a sum.
