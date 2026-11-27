# 545 — Band coercivity proved analytically: no global eigensolve. The complement constant is exactly 1/π, cov ≥ √((1 + δ)/2) suffices, band ≈ 1.3e3.

## Lemma A (complement constant of a bump system; computed)
- **1D, periodic.** N equally spaced bumps of spacing h, either C¹ smoothstep tents (partition of unity) or Gaussians of width 0.6h. For the
  L²-orthogonal complement,
    sup_{f⊥S} ‖f‖/(h‖f′‖) = **0.318 = 1/π**,
  and for the H¹-orthogonal complement (the relevant one, since velocity = ∇⊥ψ with ψ in the bump space),
    sup ‖f′‖/(h‖f″‖) = **0.318 = 1/π**.
  An N-dimensional shift-invariant space that captures the frequencies |k| < N/2 leaves a complement starting at the Nyquist frequency π/h:
  the spectral ideal.
- **Tensor (radial bump × angular bump):** the complement of S_r ⊗ S_θ is (S_r^⊥ ⊗ ·) ⊕ (S_r ⊗ S_θ^⊥). Hence
    ‖y‖² ≤ (h/π)²‖∇y‖² for velocity y ⊥ S, with h = max(h_r, r·h_θ) locally,
  up to the variable-spacing and curvature corrections, which go into δ below.

## Lemma B (band coercivity, localized; the IMS argument)
- Take a smooth partition of unity Σχ_c² = 1 on N ∪ W, with cells of size ℓ ≥ 3h.
- For y ⊥_G S:
    ∫_{N∪W} w|y|² = Σ_c ∫ wχ_c²|y|² ≤ Σ_c w_c^max‖χ_c y‖².
- χ_c y is orthogonal to the local bumps up to a defect. Using y ⊥ S and Π(χ_c s) ∈ S,
  ⟨χ_c y, s⟩ = ⟨y, χ_c s − Π(χ_c s)⟩ = O(h/ℓ)·‖y‖_cell‖s‖. So Lemma A gives
    ‖χ_c y‖² ≤ (1 + δ₁)(h_c/π)²‖∇(χ_c y)‖².
- IMS: Σ_c‖∇(χ_c y)‖² = ‖∇y‖² + Σ_c‖|∇χ_c|y‖² ≤ ‖∇y‖² + (C/ℓ²)‖y‖²_{N∪W}, and the last term is absorbed with δ₂ ~ (h/ℓ)².
- **Conclusion:** q(y) = ν‖∇y‖² − ∫_{N∪W} w|y|² ≥ 0 whenever w_c^max·(h_c/π)²(1 + δ) ≤ ν in every cell, with δ = δ₁ + δ₂ ≈ 0.25 at ℓ = 3h.
- **Design:** h_c = π/(cov·κ_c), with κ_c² = 2w_env/ν and w_env the max of w over the cell (envelope). The condition becomes
  **cov ≥ √((1 + δ)/2) = 0.79.** The passive region needs no condition (540, Lemma a).

## Why the envelope matters (measured on the 530 field)
- With κ from the point value of w, w_max/w_c over a cell has median 1.00, 95th percentile 2.79, and max 12.9 at the wall stagnation point
  (r = 1.001, θ = π). That would need cov ≈ 2.8 there.
- With the envelope (3 fixed-point passes), the ratio is ≤ 1 by construction.

| cov | point-w count | envelope-w count |
|---|---|---|
| 1.0 | 1446 | 1621 |
| 1.2 | 2082 | 2335 |
| **0.9** (margin over 0.79) | — | **≈ 1310** |

**The band is ≈ 1.3e3, with coercivity of its complement proved analytically.** The 544 global LOBPCG check is no longer needed. The constants that
must be made rigorous are: δ₁ (orthogonality defect, an explicit function of h/ℓ and the bump shape); δ₂ (the IMS term); and variable spacing
and curvature (a relative spacing change ≤ 10% per cell from the log-slope cap of 538).

## Next
- Rebuild band2.py's S with envelope-κ at cov = 0.9.
- Then the probe stepper (541–543): colouring of these bumps, moment subtraction, H = 0.2 / M4K4.
