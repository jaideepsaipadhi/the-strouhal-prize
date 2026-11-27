# 557 — Lemma F′: A2's far-wake marching estimate extended to the time-periodic problem, harmonic by harmonic

## Derivation
Parabolic far-wake linearization with time dependence (∂_t → ikΩ for harmonic k), deficit perturbation u′_k:
  ikΩu′ + u′_x − νu′_yy = 𝒫u′ + (harmonic coupling) + g_k.
In A2's similarity variables τ = ln x, η = y/√(νx), u′ = x^{−1/2}f, we have u′_x = x^{−3/2}(f_τ − f/2 − (η/2)f_η) and νu′_yy = x^{−3/2}f_ηη. So
  **f_τ = (L − ikΩe^τ)f + A e^{−τ/2}M f + Σ_{j≠0} C_j(τ) f_{k−j} + x^{3/2}g_k**,
with L = ∂_η² + (η/2)∂_η + ½ the same Ornstein–Uhlenbeck operator as A2 (self-adjoint on H = L²(e^{η²/4}dη), spectrum {0, −½, −1, …}).

## Key fact: the time-periodic term commutes with L
−ikΩe^τ is a scalar, purely imaginary multiplier. So the free propagator is exactly
  U_k(τ, s) = e^{(τ−s)L}·e^{−ikΩ(e^τ − e^s)},
with **the same norm bounds as A2** for every k:
- ‖U_k‖ ≤ e^{−(τ−s)/2} on the flux-free complement;
- ‖U_k∂_η‖ ≤ c_∂e^{−(τ−s)/2}(1 − e^{−(τ−s)})^{−1/2}.

## The zero (flux) mode for k ≠ 0
- In A2 (k = 0), the zero mode ∫f dη is removed by A1's momentum-balance border.
- For k ≠ 0 there is no border, and L gives no decay on it. **The phase supplies the integrability instead.** Its Duhamel integral is
  ∫_{τ₀}^{τ} e^{−ikΩ(e^τ − e^s)}h(s)ds. Integrating by parts in s (d/ds e^{ikΩe^s} = ikΩe^s·e^{ikΩe^s}) gives
    |∫| ≤ (2/(|k|ΩR₀))·sup|h| + (1/(|k|ΩR₀))∫|h′ − h|ds.
- The gain is **1/(|k|ΩR₀)**: at R₀ = 100 and k = 1 that is 1/38.
- The forcing of the zero mode is the deficit coupling A e^{−τ/2}M f projected on the flux. It is smooth in τ, since M is first order in η and the
  coefficients are smooth. So h′ is controlled by the same Gronwall quantity.

## Harmonic coupling
- C_j comes from the oscillating parts of the base flow, which are W's harmonics a_j(x).
- From the W48 dump, |a₁| = 9e-3 at x = 200 and decays at about 0.012 per unit length, so ∫_{τ₀}^∞|C_j|dτ ≲ |a₁(R₀)|·(1/(0.012R₀) + …).
  At R₀ = 200 this is ≈ 9e-3·0.42 ≈ 4e-3. **It is a summable perturbation across k.**

## Lemma F′ (statement)
For R₀ ≥ 100, every harmonic k satisfies
  sup_τ‖f_k(τ)‖_H ≤ (‖f_k(τ₀)‖ + C_k·sup‖x^{3/2}g_k‖)·exp(A·c_M·C_B/√R₀)·(1 + 2c_M A/(|k|ΩR₀^{3/2})),
with A = 2.065, C_B = 4.69 and c_M ≈ 3. The cross-harmonic coupling enters through a Gronwall over the vector (f_k), with a summable kernel of
total ≲ 4e-3 at R₀ = 200. **The amplification is the A2 number for every k: 7.8 at R₀ = 200, 18 at R₀ = 100.** The k ≠ 0 zero-mode factor is
≤ 1 + 6.2/(0.383·2830) ≈ 1.006 at R₀ = 200.

## Cross-check with 556
- WKB (Orr–Sommerfeld band sweep): amplification ≈ 3.7.
- Lemma F′ at R₀ = 200: ≤ 7.8. A rigorous-style bound about 2× above the modal estimate: consistent.

## What Lemma F′ inherits from A2 as open items (all marked subcritical there)
1. Sharp c_∂ and c_M: Mehler/Hermite closed forms.
2. Elliptic and pressure corrections to the parabolic model, relative O(x^{−1/2}). **Caveat:** near the band exit at x ≈ 95/k² the elliptic
   (Orr–Sommerfeld) dynamics is what drives instability. So R₀ must sit beyond the k = 1 band exit (≈ 95): R₀ = 200 is safe, R₀ = 100 is marginal.
3. Matching at R₀: the wake inflow data come from the band (computed), and the off-wake part from the DtN rows.

## Effect on the band
Wake strip to R₀ = 200: area ≈ 2e3, κ_W ≈ 1.5–2 → ≈ 700 extra columns. **Total band ≈ 2.2e3.**
