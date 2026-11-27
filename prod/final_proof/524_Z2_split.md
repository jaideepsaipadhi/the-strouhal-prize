# 524 — Splitting Z₂ at the amplitude mode; projector norm κ; what NK needs at R = 48

## Projector norm of the amplitude mode (Krylov, G-orthonormal basis; `kap.py`)
RO = 48 model, where the phase/amplitude pair is still real and separated (1.089, 0.865):
- κ(amplitude) = ‖l‖‖r‖/|⟨l, r⟩| = 6.5. Most of this is the tilt toward the phase vector (cos∠(r_phase, r_amp) = 0.85).
- With the phase component projected out, which bordering does since the phase condition absorbs it into δΩ:
  **κ_eff = 3.45**. This matches the Stuart–Landau tilt √(1 + c₃²) ≈ 2.7–3.5 (523).
- It is a Krylov value, so it is a lower bound on the true non-normality.

So **b ≈ κ_eff/λ_a + b_⊥ ≈ 3.5·73 + O(60) ≈ 300** in L²→L².
- b_⊥ is the rest. The 0.63 pair and faster modes give ≈ Φ*·T/(1 − 0.63) ≈ 65.

## gkc on how to get margin
1. **Block (vector) radii polynomial, with separate radii for the amplitude coordinate and the complement.** *Killed.* Adding the two
   inequalities gives back r ≥ Y + (K_a + K_⊥)r². Since K_a ∝ κ/λ_a still enters linearly, block radii cannot remove b_a by themselves.
2. **Weighted norm that shrinks the amplitude coordinate.** *Killed.* Same reason: the product b·L transforms covariantly, so
   rescaling one coordinate moves the factor between b and L.
3. **Structural Z₂ at the amplitude mode.** *Alive.* The amplitude part of A B(v, w) is (1/λ_a)⟨a*, B(v, w)⟩/⟨a*, a⟩. By the divergence
   theorem, ⟨a*, v·∇w⟩ = −⟨v·∇a*, w⟩, which is bounded by ‖∇a*‖_∞‖v‖‖w‖. Then
   Z₂ = κ_eff·λ_a⁻¹·ℓ_a + b_⊥L, with ℓ_a = ‖∇â*‖_∞/‖â*‖ (â* is a* normalized). This gains when ℓ_a ≪ L = 4.
   - There is also a harmonic-selection reason to hope: near Hopf, a* and a carry time harmonics ±1. B(a, a) is in harmonics 0 and ±2, so
     ⟨a*, B(a, a)⟩ = O(ε) with ε² = (Re − Re_c)/Re_c ≈ 0.07.
   - If ℓ_a ≲ 1, then Z₂ ≈ 3.5·73·ℓ_a + 65·4 → 2Y₀Z₂ at R = 48 ≈ 0.27·ℓ_a·… In b·L units this is b_eff ≈ 65 + 64ℓ_a, giving
     2Y₀bL ≈ 0.14–0.27: borderline to passing.
4. **Smaller Y₀.** *Alive.*
   - R = 48 needs **Y₀ ≲ 1.0e-4** at b = 300; it is 2.6e-4 now.
   - R = 36 (6.5e-5) passes 1.6×, but carries the −8e-6 Ω bias (521).
   - Y₀ comes from the m ≤ 128 Gibbs tail, so raising M in gal lowers it directly.
5. **Check that Y₀ itself is not under-counted.** The 520 proxy is a one-period response. The amplitude projection
   ⟨a*, F⟩/λ_a accumulates over 1/λ_a ≈ 73 ≈ 4.5 periods and was not measured. This also needs a*.

## Next computation
Items 3 and 5 both need the **adjoint amplitude mode a***, i.e. the left eigenvector of the period map at μ_a.
- The Krylov left Ritz vectors are not accurate enough for ‖∇a*‖_∞.
- What is needed: an adjoint stepper (transpose of integ6c's linearization, stepped backward in time) plus power or Arnoldi iteration at RO = 48,
  where the pair is real.
- The two numbers to extract: ℓ_a and ⟨a*, F_tail⟩.
