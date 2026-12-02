# 713 — The exterior part of Y: x̄ is not yet a single global field, and two terms are missing from 712

## What x̄ is outside r = 48 (from 505–509, 521, 527, 651–654)
The orbit is gal on the disc r < 48 with row-A closure data g (frozen correction gA, gB) taken from the exterior solver W
(wake-resolved, parabolic wake coordinates, x ≥ X0, |η| ≤ 8), and the smooth exterior (upstream/lateral) taken as harmonic per
mode. The two sides agree at r = 48 only up to the closure mismatch F_A ≈ 4e-5 (527, k = 1 row-A data). 508 found this mismatch
to be in-band (|m| ≤ M), not a truncation artefact.

## Why 712's Y is not yet the whole residual
1. **Trace jump at r = 48.** If inside and outside traces differ by [ψ] ~ F_A, the glued field has a velocity jump. Its residual
   contains a vorticity layer (strength [∂_rψ]) and a dipole layer ([ψ]). Paired with φ ∈ H²₀, the dipole term needs ‖∂_r³φ‖, which
   is not controlled by ‖Δφ‖: **F(x̄) is then not in V′ at all.**
   Fix: define x̄ globally by smooth gluing, x̄ = χ·x_gal + (1 − χ)·x_ext, with χ(r) going from 1 to 0 on an overlap annulus
   [48 − d, 48] (gal is defined there; x_ext is extended inward by its own representation, i.e. W's nudged overlap 40–48 and the
   harmonic exterior continued). Div-free gluing in stream-function form: ψ̄ = χψ_gal + (1 − χ)ψ_ext.
   The gluing residual is F_glue = commutator terms in χ′, χ″, χ‴ times (ψ_gal − ψ_ext) on the annulus, plus the nonlinear cross term
   χ(1 − χ)(u_gal − u_ext)·∇(ω_gal − ω_ext). Size ≈ ‖ψ_gal − ψ_ext‖_{overlap}·(ν/d³ + U/d²) in vorticity form, paired in V′:
   with |ψ_gal − ψ_ext| ~ 1–3e-6 (504/508 overlap, ψ) and d = 4: ~ 3e-6·(0.04/64 + 1/16) ≈ 2e-7 per unit area, i.e. **~1e-6–1e-5** after
   the V′ weights over the annulus area (~1.2e3). That is comparable to 712's total, so it must be computed, not assumed.
2. **The exterior solver's own residual.** W is converged in its solver tolerances (|dSrc| ≈ 2e-9, NK |F| < 1e-11), but its
   **discretization** residual (resolution tests, 505: mean-field differences 1e-4 at x ≈ 100 and 1.8e-3 at x ≈ 2000) is the NS residual of
   the continuous W field. It enters Y in the far-field norm (weighted, the norm of 660–664), not in the disc's V′.
   Far-field residual weight: the certified exterior inverse (≈ 158–215) multiplies it in Z/Y terms, and it is the slaved exterior's job.
   This needs a W residual estimator (strong NS residual of the W representation, in its weighted dual norm). **None exists yet.**
   The smooth harmonic exterior (upstream/lateral) has zero vorticity, so its NS residual is the linearised advection of the
   exponentially small vorticity: negligible. Its Biot–Savart consistency with W's vorticity is part of the gluing term.

## Expected sizes and verdict
- Disc (712): 1.5e-5.
- Gluing (1): ~1e-6–1e-5, to compute.
- W discretization (2): unknown. Resolution differences of 1e-4 at x ≈ 100 suggest residuals of order 1e-5–1e-4 in weighted
  norms near x = 100 (small for x < 100, where the slaved exterior's contraction ≈ 0.12 helps).
The budget allows a total Y ≲ 1e-4 (712). So **the exterior can plausibly fit, but it is unproved and could dominate.**

## Next (in order)
1. Gluing residual: build ψ̄ on the overlap annulus 40–48 from gal and the exterior representation, evaluate the strong vorticity
   residual of the glued field there (same machinery as yest48: per-element Gauss, angular FFT), in V′.
2. W residual estimator: the strong residual of W's spectral-element representation at quadrature points, in the far-field weighted dual
   norm, on x ∈ [48, 2000].
