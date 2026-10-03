# 372 — Hermite outer zone: prototype on exact Oseen solutions (proto372.py, 73 s) + stream-function closure (psi372.py, 1 s)

Test: exact far-field solutions ω_k = −κ_k(y/r)e^{x/2ν}K₁(κ_k r) + 0.3e^{x/2ν}K₀(κ_k r) (k = 0, 1; solve ikΩω + ∂ₓω = νΔω exactly).
Per ring, L²-project onto each angular basis; PDE residual of the projection (5-pt FD in r, FFT in θ), relative to sup|∂ₓω|.
Measurement floor (residual of the exact field through the same FD) = 1e-9..1e-8.
| k | r | F128 (257) | F256 (513) | F400 (801) | F8+H20 (37) |
| 0 | 60 | 4e-3 | floor | floor | floor |
| 0 | 150 | 2e-1 | 3e-5 | floor | floor |
| 0 | 300 | 6e-1 | 1e-2 | 2e-6 | floor |
| 1 | 300 | 3e-3 | 6e-5 | floor | floor |
⇒ 37 angular unknowns reach the floor at every r (×14–22 fewer than Fourier, which still fails at r = 300 with 801 for k = 0).
The REAL scale z = σ/√ν (σ = 2√r sin(θ/2)) suffices at k = 1 (no complex scale needed: |κ₁/κ₀ − 1| ≈ 0.027).
Residual is r-smooth: per-ring projections differentiate cleanly in r (no ring-to-ring noise).

Stream function (the solver's unknown is ψ): the Oseenlet wake ψ-profile is (D/2π)(θ − π erf(z/2)) — a smoothed sawtooth.
F8+H20 alone: 2e-1..5e-1 (FAILS). Adding ONE column s(θ) = θ − π erf(z/2): 3e-14..7e-13. Reason (exact): ∫He_j e^{−z²/4} = −He_{j−1}e^{−z²/4}
for j ≥ 1, so the antiderivative of the Hermite span is the span plus erf — one extra column closes ψ exactly.
⇒ Outer-zone ψ basis per harmonic: {e^{imθ}: |m| ≤ 8} ∪ {He_j(z)e^{−z²/4}: j < 20–30} ∪ {θ − π erf(z/2)}  (≈ 40–50 unknowns vs 400–800).

NOT tested (honest): the nonlinear near wake (r ≲ 60, c 0.011–0.019, stays Fourier, M ≈ 220+ at r = 30); the coupled Newton, DtN rows and
interface with the inner Fourier zone; the street's nonlinear harmonic interaction. Integration cost: outer basis depends on r through z,
so outer-element mass/stiffness/products need (r,θ)-quadrature per radial node (not a tensor Fourier convolution) — a new outer-zone
assembly in gal, the main remaining build.

## 373: NONLINEAR far-wake model (wake373.py, 107 s)
Boundary-layer deficit u (with continuity v and (1−u) advection) + k=1 street w (iΩ, advected by 1−u), Reynolds-stress coupling
−½∂_y|w|²; data at x=60 (u 0.12·Gaussian·(1+η²/8), w = shifted Gaussians ±1.5 + odd part), marched to x=300 in η = y/√(νx).
Hermite-projected dynamics vs fine-FD reference, rel. max error at x=300:
| scale s | n=10 | 20 | 30 | 40 |
| 1.0 | 9e-3 / 8e-2 | 5e-4 / 7e-3 | 1e-4 / 1e-3 | 3e-5 / 1e-4 |
| 0.8 | 2e-3 / 3e-2 | 1e-4 / 6e-4 | 9e-6 / 2e-5 | 1e-6 / 2e-6 |   (u / w)
Geometric, ~×10 per 10 functions at s=0.8; nonlinearity costs vs the linear test (floor at n=20). Extrapolated 1e-9: n ≈ 70 at s ≈ 0.7–0.8.
⇒ outer zone ≈ 17 (F8) + 70 (Hermite) + 1 (erf) ≈ 90 angular unknowns per harmonic, vs 485–520 Fourier. Plan holds.
