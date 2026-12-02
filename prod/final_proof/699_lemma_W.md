# 699 — Lemma W (Lyapunov weight): M = sup‖U(t,s)‖ ≲ 2e3 over a period, against 1.4e9 from sup S_eff

## Statement
Let w(x,t) > 0 be T-periodic and satisfy
  w_t + Ū·∇w + νΔw + 2 S_eff w ≤ 2λ w   in the disc,   (W)
with S_eff = (e − ν/(8(r−1)²))₊, e the compressive strain eigenvalue (530). The weighted energy identity gives
  d/dt ½∫w|u|² = ½∫(w_t + Ū·∇w + νΔw)|u|² − ∫w u·S̄u − ν∫w|∇u|² + ∫p u·∇w + (flux at r = R).
The rotation part is skew and is dropped. Hardy, with ν′ = ν/2 kept, pays for the wall part of the strain, as in 530. Then (W) gives
  ‖U(t,s)‖ ≤ e^{λ(t−s)} (sup w / inf w)^{1/2}, up to the commutator ∫p u·∇w and the inflow flux.

## Construction (lyapw.py)
Take τ = −t and solve the forced periodic problem w_τ = Ū·∇w + ν′Δw + 2S_eff w − 2λw + 1 (equality, so (W) holds).
- The S = 0 comparison gives inf w ≥ 1/(2λ), with no localisation problem.
- The unforced principal exponent, energy rate λ₁ ≈ 0.167, means a norm growth of e^{2.7} ≈ 15 per period at best.
  The principal eigenfunction is localised (spread 1e18), and a floor max(w, c) fails.

| λ | sup w | M ≤ e^{λT}·√(sup w/inf w) |
|---|---|---|
| 0.20 | 3.8e4 | 3.3e3 |
| 0.25 | 2.0e3 (2.4e3 on the 120×144 grid) | 1.9e3 (2.1e3) |
| 0.30 | 3.2e2 (3.9e2) | 1.9e3 (2.1e3) |
| 0.40 | 35 | 3.7e3 |
| 0.70 | 3.5 | 2.2e5 |
For comparison, sup S_eff = 1.29 on this grid gives e^{21} ≈ 1.4e9. **The gain is about 7e5.**
Grid 80×96 → 120×144: M changes by 10%. Explicit upwind (its numerical diffusion is not part of (W)), so a
verification pass is needed: evaluate the residual of (W) on the computed w and absorb its positive part into λ.

## Open items in Lemma W
1. **Pressure commutator.** ∫p u·∇w = ∫w p (u·∇ln w). On the 120×144 grid, sup|r⁻¹∂_θ ln w| = 3.4 and
   sup|∂_r ln w| = 421, but only in the wall layer (r < 3; 1.4 beyond). At a no-slip wall u_r = O((r−1)²),
   since ∂_r u_r = 0 by incompressibility. So |u·∇ln w| ≤ |∂_r ln w|(r−1)²·sup|∂²_r u_r| + |r⁻¹∂_θ ln w||u_θ|. The radial
   jump is harmless if |∂_r ln w|(r−1)² stays O(1), which is to check. Then a weighted pressure estimate
   ‖√w p‖ ≤ C_p‖√w u‖ closes it as an extra δλ = C_p·sup|∇ln w|_eff.
2. **Flux at r = R.** Outflow arcs remove ½∫(Ū·n)w|u|². On the inflow arcs the disc's boundary rows (row A data,
   Oseen row B) fix the incoming flux. For U(t,s) with homogeneous tables only the potential part enters there.
   It needs a bound by the interior energy, which is a trace/harmonic estimate.
3. **Verification** of (W) on the computed w (item above).

## Consequence for 697/698
With M ≈ 2e3:
- the validated-integrator error of SDC is ≤ M·T·(defect) ≈ 3.3e4·defect, so a relative defect of ~1e-6 gives ~3e-2;
- the loop-solve a-posteriori check is trivial;
- the G-truncation tail (algebraic in m) gets M·m*^{−3/2}·|∇Ω̄| ~ 2e3·0.05·m*^{−3/2}, which is still too big unless m* is
  large. **So keep G full**, and use 697's per-column work with an exact loop: block Krylov with residuals checked
  per column, cheap now that M is moderate.
