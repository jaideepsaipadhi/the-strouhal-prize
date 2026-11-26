# 509 — dual-norm weights of Y (R = 60): what is rigorous, what remains

Y := ‖R‖_{V′}, V = H¹₀ divergence-free velocity, ‖v‖_V = ‖∇v‖ (doc 494). For v = ∇^⊥φ with φ ∈ H²₀(exterior) we have
⟨R, v⟩ = ∫∫ r_ω φ, where r_ω is the strong vorticity residual, and ‖∇v‖ = ‖D²φ‖ = ‖Δφ‖ (exact for H²₀). yest (doc 495) splits r_ω into
three pieces. Here is the status of each piece's weight.

## 1. In-band, radial: rigorous up to C_I
Galerkin orthogonality against gal's test space (full in θ and t inside the band), together with ‖φ − P_hφ‖ ≤ (h/πp)²‖∂_r²φ‖ ≤ (h/πp)²‖Δφ‖
(Babuška–Suri type constant for the C¹ element space, still to be cited precisely). Value at R = 60: 2.83e-6, with exact quadrature (doc 508).

## 2. m-tail (|m| > M): weight (r/m)² is RIGOROUS
**Lemma.** For φ_m ∈ H²₀(1, ∞; r dr) with Δ_m = ∂_r² + r⁻¹∂_r − m²/r², and A = ∫|φ|² r⁻³ dr, B = ∫|φ′|² r⁻¹ dr:

  ‖Δ_mφ‖² = ‖Lφ‖² + m⁴A + 2m²(B − 2A),

where L = ∂_r² + r⁻¹∂_r. This uses −Re⟨Lφ, φ/r²⟩ = B − 2A, which follows from φ(1) = 0 and integration by parts. Hence
‖(m²/r²)φ_m‖ ≤ (1 − 4/m²)^{-1/2} ‖Δ_mφ_m‖. Pairing mode by mode,

  |⟨Q_M r_ω, φ⟩| ≤ (1 − 4/129²)^{-1/2} [Σ_{|m|>M} ∫ (r/m)⁴ |r_{ω,m}|²]^{1/2} ‖Δφ‖.

This is exactly yest's weight (wq = (r/m)²). **The m-tail 1.98e-4 is a rigorous V′ bound**, times 1.0001, with quadrature already exact (doc 506).

## 3. k-tail (|k| > K): yest's figure 6.2e-6 is NOT a V′ bound
It is unweighted. Pairing with φ needs a weight.
- For |m| ≥ 3 the Lemma applies and gives (r/|m|)² weights with factor (1 − 4/m²)^{-1/2}. Measured (KTW=1): **9.6e-6**, rigorous.
- For |m| ≤ 2 we need ‖r^{-2}φ_m‖ ≤ C_m ‖Δ_mφ_m‖.
  - m = 2: the identity plus the weighted Hardy inequality A ≤ B (a = −1, sharp constant 1) give 8A ≤ ‖Δ₂φ‖², so ‖φ₂/r²‖ ≤ 0.354‖Δφ‖.
  - m = 0, 1: the same route degenerates, because the Hardy constant 1 is sharp. These need either a sharper argument (Green's function
    estimate, or pairing in a different weight r^{-β}, β < 2) or computed constants.
  - The relevant data norm is [∫ r⁴ |r_{ω,k,m}|²]^{1/2} over |k| > K, |m| ≤ 2: **8.3e-5**. Its unweighted norm is 7.5e-8, so the r² weight is what makes it large.
  - So the low-m k-tail contributes **C_{0,1} × 8.3e-5**. With C ~ 1 it is comparable to the m-tail.

## Status
Y(R = 60) ≤ 2.83e-6 (radial, C_I pending) + 1.98e-4 (m-tail, rigorous) + 9.6e-6 (k-tail, |m| ≥ 3, rigorous) + C₀,₁ · 8.3e-5 (open)
+ weak-residual term (about 1e-7). **Open lemma: C₀ and C₁**, the r⁻²-weighted Green's bounds for m = 0 and m = 1 on (1, ∞) with
double Dirichlet data at r = 1. Alternatively, raise K. The |m| ≤ 2 part of the k-tail falls with K.
