# 365 — Angular resolution needed for Y1, from the wake's Gaussian width (analytic + 363 calibration)

Far wake deficit ~ A·exp(−U y²/(4νx)), y ≈ rθ, x ≈ r ⇒ in θ: exp(−rθ²/(4ν)) ⇒ Fourier coefficients ∝ exp(−m²ν/r) (exact for a Gaussian).
So the band-edge defect at truncation M obeys A(r) ≈ A₀ exp(−c M²/r): theory c = ν = 0.0308; 363's measured fit (a = 331 at M = 128)
gives c = 0.0202 (≈ 0.66ν). The quadratic term has exp(−cM²/(2r)) but carries A² ≈ 1e-2; with the empirical c the linear term binds.

Required M(r) = sqrt(r·ln(A₀/τ)/c), A₀ = 0.075, c = 0.0202 (empirical, conservative vs theory):
  τ = 1e-8:  r 45: 188 | 62: 220 | 100: 280 | 150: 343 | 200: 396 | 250: 443 | 300: 485
  τ = 1e-9:  r 45: 201 | 62: 236 | 100: 300 | 150: 367 | 200: 424 | 250: 473 | 300: 519
(theory c = ν gives ≈ 0.81× these.)

Consequences:
- The Y1 per-region targets (351 §4: ~1e-9–1e-8, ×2 after 364) need M_out ≈ 485–520 at r = 300 and M_in ≈ 220–236 at r_d = 62.
  The zone design 192/400 is sized for the gate-1 targets (1e-6–1e-5), not Y1: it reaches τ ≈ 1e-8 only out to r ≈ 200.
- M ∝ sqrt(r) is forced by the polar Fourier basis. No norm or budget change removes it (sidestep B: gain flat in m).
- Basis fix: in the outer zone the wake has O(1) width in η = y/sqrt(νx); a Hermite/η basis needs n ≈ O(ln(1/τ)) ≈ 20–40 modes
  independent of r, vs 400–520 Fourier modes (≈ ×10 fewer angular unknowns). This is 350 §0's wake-adapted angular basis.
Status: scaling PROVED for the Gaussian model; constant c IND (363 fit). Script: seconds (inline python).
