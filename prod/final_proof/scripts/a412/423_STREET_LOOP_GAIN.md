# 423 — 422 item 3: the linearised W exterior about the computed street at R₀ = 100 has coupling-loop spectral radius 0.354

Status 2026-11-18. RUN (a412/w_lin.py; float, IND). W solution of 417 (x₀ = 100, inflow from R180, A₁ ≈ 1.5, K_W = 3, ND 16, NE 32).
G = L_diag⁻¹ C, L_diag = mean Jacobian ⊕ per-k street operators linearised about the computed mean (exact LU), C = all street-induced couplings
(street → mean Reynolds term; mean → street coefficients ū, v̄, ∇ω̄; street ↔ street triads), real-stacked, ~6.5e4 unknowns.

- **Spectral radius ρ(G) = 0.354** (ARPACK; top pair 0.3537, next 0.3274). Matches the observed Picard/alternation contraction (0.1–0.3).
  ⇒ DF(x̄) = L_diag(I − G) is invertible with ‖(I − G)⁻¹‖ governed by 1/(1 − 0.354) in an adapted norm. **At R₀ = 100 the street exterior is a well-conditioned
  linear problem about the true street — no fold.** The 421 obstruction is a property of the small-amplitude lemma, not of the problem.
- **But not in a naive norm:** one-step block gains in the unscaled sup norm (random-sign probes, lower bounds) have Perron root ≥ 2.39 (largest: k1 → W 204, k1 → φ 17.9,
  k1 ↔ k2 0.85/0.89); ‖Gᵐv‖^{1/m} → 0.66 (smooth probe) / 1.25 (rough probe) by m = 8, slowly approaching ρ. The blocks carry very different scales (W = xω, φ ~ ψ),
  so a one-step Neumann bound needs a norm adapted to those scales and to x (weights), or the proof must use a computer-assisted inverse of (I − G) (finite matrix + tail),
  i.e. certinv-type certification on the W grid — which is where the proof is heading anyway.

## Status of "R₀ = 100 for the street"
| item | status |
|---|---|
| linearised exterior about x̄ invertible at R₀ = 100 | **numerically yes, ρ = 0.354** (float, K_W 3, one resolution) |
| a norm with a provable one-step gain < 1 | OPEN (naive sup ≥ 2.4; needs scale/x weights or certified (I − G)⁻¹) |
| K_W ≥ 6, resolution, lateral DtN effects on ρ | OPEN (checks) |
| certified per-k inverses 𝓛_k⁻¹ (242/289/379 machinery about the W mean) | OPEN (proof work) |
| W residual Y on x > 100 at proof accuracy | OPEN (orbit work, 417–420) |

## Robustness (2026-11-19)
| K_W | ND | NE | EM | ρ(G) |
|---|---|---|---|---|
| 3 | 16 | 32 | 8 | 0.3537 |
| 6 | 16 | 32 | 8 | 0.3521 |
| 3 | 20 | 40 | 8 | 0.3490 |
| 3 | 16 | 36 | 10 | 0.3423 |
Stable at ≈ 0.34–0.35: k ≥ 4 harmonics add nothing, resolution moves it by 1 %, lateral width by 3 %. The exact lateral DtN (S3) remains to be checked, but nothing points to ρ near 1.
Remaining for the street at R₀ = 100: the adapted norm / certified (I − G)⁻¹, certified per-k inverses, and W accuracy.
