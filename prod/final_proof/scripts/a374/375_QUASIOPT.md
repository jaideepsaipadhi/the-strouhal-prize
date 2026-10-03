# 375 — Galerkin quasi-optimality replaces the 2-D self-consistent test (PROVED) + radial smoothness of hybrid coefficients (4 s)

Lemma Q. Let V_h = (radial elements) ⊗ (hybrid angular basis), P the Galerkin projector (test = trial), u* the true orbit, v ∈ V_h any
approximant, x̄ ∈ V_h the Galerkin solution (P F(x̄) = 0), δ = x̄ − v. Since F is exactly quadratic (01_NK),
  P F(v) + P DF(v) δ + P B(δ,δ) = 0  ⇒  δ = −(P DF P)⁻¹ P F(v) + O(‖F(v)‖²),
  F(x̄) = [I − DF (P DF P)⁻¹ P] F(v) + B(δ,δ),
  A F(x̄) = [A − A DF (P DF P)⁻¹ P] F(v) + A B(δ,δ)  =  [(A − DF⁻¹) + (DF⁻¹ − (P DF P)⁻¹P)] F(v) + O(‖F(v)‖²).
Hence  Y = ‖A F(x̄)‖ ≤ (Z₀‖DF⁻¹‖ + ‖DF⁻¹ − (PDFP)⁻¹P‖)·‖F(v)‖ + quadratic, i.e. the Galerkin orbit's Y is the BEST-APPROXIMANT residual
times a stability factor built from the same inverse the NK certifies anyway (N_A / certinv2 at production). No separate 2-D
self-consistency gate is needed: the residual of a projection of the true field (what proto372/373 measured) is the right quantity.
(374's collocation prototype failed for a scheme reason — r-collocation of a 4th-order advection-dominated problem — not covered by Q.)

Best-approximant residual ‖F(v)‖ splits (tensor product) into angular + radial parts:
- angular: 372 (linear, floor 1e-9 at n = 20) and 373 (nonlinear BL model, 1e-6 at n = 40, extrapolated 1e-9 at n ≈ 70, s 0.7–0.8).
- radial (radial375.py, exact Oseen far fields on [60, 300], hybrid coefficients per ring, street phase e^{−ikΩr/U_c} removed):
  Chebyshev coefficient decay at degree 4/8/12/16/24/32:
    k = 0:          4e-2 8e-4 2e-5 3e-7 2e-10 6e-14
    k = 1, U_c 1.0: 7e-2 1e-3 3e-5 7e-7 3e-10 2e-13
    k = 1, U_c .88: 8e-1 3e-1 6e-3 3e-5 4e-10 2e-13   (wrong phase speed only delays convergence)
  ⇒ coefficient functions are analytic in r across the WHOLE outer zone: ONE element of degree ~26 (or 3 of degree ~10) reaches 1e-10.
  Contrast: the Fourier outer zone needed street-wavelength (λ ≈ 14) radial grading. Phase speed U_c: use the orbit's measured value.
Production outer zone: angular 17 (F8) + ~70 (Hermite, s 0.7–0.8) + 1 (erf); radial 1–3 elements, degree ~26/~10, street phase factored per k.
Status: Lemma Q PROVED (algebra; F quadratic); best-approximation parts MEASURED (seconds). Residual risk moves entirely to: the near-wake
Fourier zone (r ≲ 60) and the production stability constant (already an orbit-side item).
