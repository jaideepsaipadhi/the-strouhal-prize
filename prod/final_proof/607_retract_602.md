# 607 — Retraction of 602 (and the premise of 603). I wrote both without rereading 523/530–534. The prior analysis stands: shooting (period map) is the right formulation, and its Z₂ is bounded by the duality/dissipation form. 602's e^{λT} argument is the Route A that 532 had already killed.

## What 602 got wrong
- 602 claimed that Z₂ of the period map can only be bounded through Gronwall, giving ~e^{λT} ~ 10⁷–10¹⁴. That is Route A of 532, explicitly killed there.
- **532, Route C:** Z₂,s ≤ 2c_L·Φ*·√(ΓΓ*)/ν, with Γ and Γ* the forward/adjoint dissipation over one period. It has no exponential and no smoothing singularity. The expected value is Z₂ ≈ 26–105 against the NK requirement Z₂ < 180.
- **531** measured ‖D²Φ_T[v, v]‖ ≈ 0.10–0.33 per unit v directly.
- 602 recommended switching to space-time Fourier zero-finding. **530** had already shown that formulation has a fatal time tail: high harmonics decay only through resonance, giving ε_t(K) ≈ S_eff|U|²/(ν′K²Ω²), which needs K_t ≈ 100 for ε_t = 0.02. That is why the project moved to shooting. The 10-harmonic gal orbit is fine as an orbit, with Y small, but its space-time Jacobian is not a good NK operator.
- 603's sizing ("time is cheap, K ≈ 10") is therefore beside the point. The orbit's harmonics decay fast; the operator's time tail does not.

## What survives from 596–606
- **601: b on the closed coupled model.** The slow pair is μ ≈ 0.88 ± 0.16i, and ‖(I−Ψ)⁻¹‖ ≈ 8.2–8.6 on its subspace. This agrees with **523** (RO=60 sponge model: ‖(I − M_c)⁻¹‖ = 4.5, Σ‖M_cⁿ‖ = 8.0, near-neutral pair = phase + Hopf amplitude, μ_a ≈ 0.865). 523's larger "b ≳ 73" is the L^∞_t-norm (∫‖Φ‖dτ) version, not the period-map one. So 601 re-derived the amplitude mode on the coupled model; it is consistent, but not new.
- **600/601: no interface reflection** (blob test, ratio 0.034). This is a new check, specific to the PERX coupling, and useful.
- **604/605: far-wake physics.** Gaussian-wake OS at Re_w ≈ 16–20 is locally unstable only to x ≈ 72/k², with a finite gain of about 2–3. The orbit's mean wake is self-similar by r ≈ 40 (b² slope = 4ν, x₀ ≈ −20), and the momentum flux is still being drained by the street. Check against 553 (far wake convective) and 555/556 (far-field gap, far wake bounded) before treating any of it as new.
- **606 corrected:** the exterior nonlinearity enters through g (419).

## Where the shooting route actually stands (to re-read before the next step)
- 533 (Γ measured), 534 (Z₁ in shooting form), 535–546 (tail lemma, band build, coercivity), 551–562: the decision in 562 that coupled gal + W linear runs are unavoidable for the band columns. The a412 coupled disc/strip stepper (563 onward) is that build.
- So the NK constants needed from the coupled stepper are Φ*, Γ, Γ* (Lanczos on period quadratic forms), b_s (bordered (I − M)⁻¹), and Y₀. 601's 8.2–8.6 is a lower bound for b_s on this model.

## Next
Read 533/534 and the 56x decision trail. Then measure Γ and Φ* on the closed coupled model (PERX, NPER=5), using the same Lanczos-on-quadratic-form scheme as 533. That plugs directly into 532 Route C.
