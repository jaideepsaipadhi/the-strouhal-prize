# Referee report on 389 (complex-time decay, incl. §6 moment form), 2026-11-18

**Verdict: Lemma 389 and the §6 sharpening ACCEPT. Numbers IND. One overclaim AMENDED (R389-3).**

Checked:
1. Conjugation: block (k, l) of e^{αD}Me^{−αD} for multiplication by U_j e^{ijt} carries e^{α(k−l)} = e^{αj}, so U → U(t − iα). ✓ Leray, ∂_t and Δ commute with D. ✓
   Q commutes with D, so e^{αD}QLQe^{−αD} = QL_αQ. ✓
2. Step 1 with complex u: Re⟨(V·∇)u, u⟩ = ½∫V·∇|u|² = 0 (V real, divergence-free, u|∂B = 0). ✓ Re⟨i(W·∇)u, u⟩ = −Im⟨(W·∇)u, u⟩, bounded by Cauchy–Schwarz. ✓
   Stretching: Re(ū_j u_i) is symmetric, so the V-part is ≥ −σ(V)|u|². Im(ū_j u_i) is antisymmetric, so the W-part only sees the antisymmetric part of ∇W, which is ≤ ‖∇W‖.
   Included in σ_α. ✓
3. Step 2: |Re⟨∂_t u, Hu⟩| = Σ|k|Ω‖u_k‖² (orientation as in 04). Re⟨ν∇u, H∇u⟩ = 0 because H is skew-adjoint. Both hold for complex u. ✓
4. Step 3 and §6: y ≤ x√e/ν + √(ax/ν) + x√(c/ν) from νy² ≤ ax + cx² + xy√e. ✓ The Hilbert step multiplies it by √b. ✓ √(bc) and √(be) are
   concave, so T**_α is a concave programme over the convex hull. ✓ Mixing across points (b from the free stream, e from the wake) is allowed by the hull,
   and the Frank–Wolfe check includes it. ✓
5. Surjectivity: continuity in α' ∈ [0, α]. L_{α'} − L is a relatively bounded first-order perturbation, the a priori bound is uniform, and invertibility at α' = 0
   holds by 09 Lemma S2. Standard continuity method. ✓ (This must be written out once in the final text.)
6. Decay: ‖T_{kl}‖ ≤ ‖e^{αD}Te^{−αD}‖e^{−α(k−l)}, and symmetrically with −α. ✓

Findings:
- **R389-1 (IND inputs).** U₁ ≈ 0.35 at Re 50 is a Landau rescaling of Re 65 ring data. The cosh growth "3ΔC" of g and σ and the wake/free-stream
  model points are guesses. The table can move by a factor ~1.5 in w. The orbit's enclosures of (Ū_α, g_α, σ_α, W̄_α) decide it.
- **R389-2 (inherited).** R387-1: a thin separated shear layer raises T*. Then k_c moves up by 10–20, but §6 still applies.
- **R389-3 (overclaim, AMENDED).** §3 said the Re 65 model "reproduces 105's ≈ 120 band end". The model gives a certified cut of 60–70 plus a buffer of 120–190,
  i.e. ≈ 180–260 handled harmonics. That is consistent in order of magnitude only. Corrected reading: "Re 65 is infeasible for this mechanism, consistent with
  105's empirical difficulty."
- **R389-4.** The leak ε_E ≲ ℓτ_αe^{−αw} is an estimate. The proof uses 388's finite computation of ε_E. Unchanged.
