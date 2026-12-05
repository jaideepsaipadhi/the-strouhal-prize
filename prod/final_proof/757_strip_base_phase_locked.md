# 757 — The prescribed strip base is phase-locked to the disc orbit; route (i) of 756 becomes concrete

Scripts `scripts/a412/phmatch.py` (orbit vorticity harmonics from R48M176 via integ5 → /tmp/orbz.npz) and
`phmatch2.py`. Compare the time-harmonic-k vorticity of the disc orbit, Σ_m z_k,m(r) e^{imθ}, with the strip base
harmonic wb[k] at all strip grid points with 38 < r < 46 (the disc/strip overlap). Least-squares complex factor c:

| k | ‖orbit‖ | ‖strip base‖ | c | rel. misfit | arg c at x ≈ 38 / 41 / 44 |
|---|---|---|---|---|---|
| 1 | 1.637 | 1.630 | 0.9961 e^{−0.0004i} | 0.7 % | −0.0002 / −0.0004 / −0.0004 |
| 2 | 0.486 | 0.480 | 0.9861 e^{−0.0003i} | 1.5 % | −0.0002 / −0.0003 / −0.0002 |

Ω agrees to all digits (0.38315843745). So the far-wake base is the orbit's own continuation with the same time
origin: phase offset ≤ 4e-4 rad, amplitude within 0.4 % (k=1) and 1.4 % (k=2). It is not an independent clock.
The 756 problem is therefore only one of formulation: the phase and frequency are hard-coded instead of being
unknowns.

Route (i), concretely.
- Unknowns: (Y, carry, θ, Ω). The strip base is evaluated at t + θ/Ω with frequency Ω (`S.vel`, `S.wb` use
  k·Ω·t), the history period is TP = 2π/Ω, and the phase dispersion ph(x) is scaled with Ω.
- Bordering columns:
  - c_θ = response of one period to the forcing δ(base) = Ω⁻¹ ∂_t(base), through the strip's base-flow terms
    (Ut, Vt, WXt, WYt in libstrip `rhs`) and `qhist`;
  - c_Ω = the same for ∂_Ω(base) plus the change of period length (one extra sub-step derivative).
  Each costs one linear period map with a forcing.
- Rows: the 154/530 phase condition on the disc unknowns, and the period closure.
- Expected effect: [[E − I, c_θ, c_Ω]] acquires the symmetry relation (E − I)ẋ ≈ −c_θ, with ẋ the time derivative
  of the extended orbit state, up to the base misfit. That restores the μ = 1 direction that 755 found missing.
  The bordered operator is then invertible, with T an output.
- The overlap misfit (0.7–1.5 %) sits in r < 46, where the strip state is overwritten by the disc each step
  (z[inD] = zD). Whether any of it leaks into the residual has to be checked against the gluing term of Y
  (1.8e-5).

Next: implement ∂_t base (analytic: ik Ω wb[k] e^{ikΩt}, and the same for Uk, Vk) as a forcing in a linear strip
period, build c_θ, and test (E − I)ẋ + c_θ ≈ 0 on the extended orbit derivative.
