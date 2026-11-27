# 558 — Lemma F′ (557) is wrong for k ≠ 0. The kΩ terms do not reduce to a commuting phase, and the parabolic model is invalid for oscillating harmonics.

## What 557 missed
A2's corrected derivation (A_GROUP_PROOF §A2 step 3) shows that M f contains **∂_τ f terms**: G∂_τ f (from u₀u′_x) and G′∫∂_τ f (from V′u₀_y).
For k = 0 they are small and are moved to the left side at the cost of (1 − A/√R₀)⁻¹. For harmonic k ≠ 0, ∂_τ f carries −ikΩe^τ f, so:
1. **Deficit advection (u₀u′_x):** this contributes −ikΩA e^{τ/2}G(η)f, an imaginary potential of size kΩA√x. It **does not commute** with L
   (it is η-dependent), but it is skew in H. So the free propagator e^{τ(L − iV)} is still a contraction on H. Without the flux-free
   projection, though, there is no decay: V couples the zero mode.
2. **Induced transverse velocity (V′u₀_y, nonlocal):** this contributes a term of size kΩA e^{τ/2}(nonlocal) that is **not skew**. A Gronwall
   argument on it gives exp(∫kΩA e^{τ/2}dτ) = exp(2kΩA√x), which is useless. This term is the inviscid (Rayleigh) shear mechanism.
3. **The parabolic (boundary-layer) model itself is invalid for k ≠ 0.** The streamwise wavelength 2π/(kΩ) = 16.4/k is comparable to the wake
   width (b = 5.7 at x = 200), so pressure and ∂_xx are O(1). This is the Orr–Sommerfeld regime, not the parabolic one.

**Retracted from 557:** "same bounds per harmonic", the k ≠ 0 phase-integrability gain, and the amplification 7.8 for k ≠ 0.
**Kept:** k = 0 (A2/Theorem A in A_GROUP_PROOF, Γ(200) = 5.5 with the sharp c_M already derived there), and the harmonic-coupling estimate.

## What is true for k ≠ 0, and what is needed
- **Physics (WKB, 556):** beyond the band exit (x ≈ 95/k²), frequency kΩ is spatially stable, and perturbations decay downstream. The orbit's
  own harmonic a₁(x) decays at about 0.012 per unit length beyond x ≈ 150 (W data).
- **A rigorous statement needs a slowly-varying elliptic (Orr–Sommerfeld-type) spatial-stability estimate at fixed frequency** in the stable regime,
  with explicit constants. This is a genuinely harder lemma than A2. It is not a parabolic marching problem.
- **Pragmatic alternative:** extend the computed band for k ≠ 0 content along the wake until the harmonic amplitude, both the orbit's a_k and the
  perturbation decay, makes the remaining far field perturbative in the crudest norm.
  - At decay 0.012 per unit, a factor e^{−5} needs Δx ≈ 400 beyond the band exit, i.e. to x ≈ 500. That is roughly 552's band, about 4e3 columns total.
  - Beyond that, crude bounds suffice, provided the k ≠ 0 coupling to the k = 0 block (which A2 controls) is through the orbit harmonics a_j,
    which are ≤ e^{−5} there.

## Status of the far field
| part | status |
|---|---|
| k = 0 (mean) beyond R₀ = 200 | A2 / Theorem A (repo), Γ ≈ 5.5. The elliptic correction ε_ell < 0.3 is still to be made rigorous. |
| k ≠ 0 between the band exit and x ≈ 500 | **open**: either an elliptic spatial-stability lemma, or computed band columns (W linear stepper) |
| k ≠ 0 beyond x ≈ 500 | perturbative, crude bound via orbit-harmonic decay e^{−5} |
| passive region | 540 Lemma (a) (proved) |
| near-body truncation | 552 Lemma T (to write) |
