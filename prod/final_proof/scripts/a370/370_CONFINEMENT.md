# 370 — Exponential confinement of the far-field vorticity; why Hermite-in-η is the exact outer basis (PROVED for the Oseen part)

Setting: outside the nonlinear near wake, harmonic k of the vorticity solves the uniform-stream Oseen equation
  ikΩω + ∂ₓω − νΔω = 0  on an exterior region, ω → 0 at ∞.
Substitute ω = e^{x/(2ν)} v:  Δv − κ_k² v = 0,  κ_k = (2ν)⁻¹ √(1 + 4iνkΩ),  Re κ_k ≥ 1/(2ν).

Lemma 1 (confinement). For data on a circle r = R₀, |ω(x,y)| ≤ C·(R₀/r)^{1/2}·exp(−s/(2ν) − (Re κ_k − 1/(2ν))·r),  s = r − x,
for r ≥ R₀ (C from the circle data via the modified-Helmholtz Green's function K₀(κ|z−z'|) ~ e^{−Re κ|z−z'|}; |z−z'| ≥ r − R₀).
Consequences:
 (i) On a circle of radius r, |ω(θ)| ≲ e^{−r(1−cosθ)/(2ν)} ≈ e^{−rθ²/(4ν)} ⇒ Fourier coefficients ~ e^{−m²ν/r}: doc 365's c = ν is now
     DERIVED for the Oseen part (measured c = 0.030–0.031 at r 80–100 for k = 0, 369). The near wake (r ≲ 60) is nonlinear and decays
     slower (c 0.011–0.019, 369) — Lemma 1 does not apply there.
 (ii) Upstream (θ near π, s ≈ 2r) true vorticity is ≤ e^{−r/ν}: e^{−975} at r = 30. So 369's upstream k = 0 feature (3% of the wake peak)
     is a PROVED artefact of the discrete orbit (angular ringing), not physics.
 (iii) Axial street decay per harmonic: Re κ_k − 1/(2ν) = 5.93e-3 (k=1), 2.37e-2 (k=2), 0.360 (k=8) for the uniform stream;
     measured γ₁ = 3.96e-3 (deficit-reduced; same order). k ≥ 3 harmonics are negligible far downstream.

Lemma 2 (separation ⇒ basis). In parabolic coordinates x = (τ² − σ²)/2, y = στ, Δ = (σ² + τ²)⁻¹(∂σ² + ∂τ²), so Δv = κ²v becomes
  v_σσ + v_ττ = κ²(σ² + τ²) v,  which separates: S″ − (κ²σ² − λ)S = 0, T″ − (κ²τ² + λ)T = 0.
S is a parabolic-cylinder (Weber) function of √(2κ)·σ, i.e. a Hermite function He_j(√(2κ)σ)e^{−κσ²/2} for the decaying branch
(λ = κ(2j+1)). With σ = sign(y)√(2s) ≈ y/√x near the axis, κσ² ≈ y²/(2νx) = η²/2 at k = 0:
  e^{x/(2ν)}·e^{−κσ²/2}(...) reproduces the Gaussian e^{−η²/4} and its Hermite family exactly.
⇒ For the linear far field, the Hermite functions of η are the EXACT separated eigenbasis, not just an efficient one; at k ≠ 0 the scale is
√(2κ_k) (complex), i.e. per-harmonic Hermite scale s_k = |√(κ_k·2ν)|⁻¹ ≈ 1 − O(νkΩ). The 1-D convergence (365: 1e-13 at n 20) is the
spectral convergence of a smooth nonlinear correction on top of this exact basis.

What this closes / changes:
- 365's M(r) law is now a theorem for r beyond the nonlinear wake; Fourier truncation error there is exactly the Gaussian tail.
- The outer-zone basis should be: per harmonic k, Hermite functions in √(2κ_k)σ (complex scale for k ≠ 0), plus low Fourier modes for the
  potential (irrotational) part — this is the analytic form of the "Hermite outer zone". Off-wake vorticity is provably e^{−s/(2ν)}-small,
  so the low-Fourier block only needs the stream function's potential part (harmonic ⇒ r^{−|m|}: few modes).
- The orbit-side ringing (369) is certified artefact: it will be visible in, and must be removed by, the residual — consistent with Y1 failing ×1e5.
Status: Lemma 1 PROVED modulo the explicit Green-function constant (standard K₀ bounds); Lemma 2 PROVED (classical separation).
