# 897 — C ≤ 0.40 (lemma), ‖𝒜‖ corrected to 5.2e3 with one dominant mode, and a two-mode budget that closes

The lemma is proved. All other numbers are floating point, on grid g1 with K = 13 and a frozen closure (no Γ).

## 1. Lemma (sup bound, any planar domain)
Let D ⊂ ℝ² be open, h ∈ H¹₀(D) (complex vector valued), Δh ∈ L²(D). Then
 ‖h‖²_∞ ≤ (1/2π)(‖h‖‖Δh‖ + ‖∇h‖²).

*Proof.* Fix x, a unit vector e and μ > 0. Then e·h = (μ − Δ)⁻¹_D [(μ − Δ) e·h]. By the maximum principle the Dirichlet Green function of μ − Δ on D is at most the whole-plane one, G_μ, and ‖G_μ‖²₂ = ∫ (2π)⁻²(|ξ|² + μ)⁻² dξ = 1/(4πμ). So |e·h(x)|² ≤ ‖(μ − Δ)e·h‖²/(4πμ) = (1/4π)(‖Δh‖²/μ + 2‖∇h‖² + μ‖h‖²) at most, with norms of h on the right. Take μ = ‖Δh‖/‖h‖. ∎

## 2. The constant
For divergence-free h ∈ H¹₀, h·∇h = ω h^⊥ + ∇(|h|²/2), so ‖P(h·∇h)‖ ≤ ‖ω h‖ and ‖ω‖ = ‖∇h‖.
Use the ℓ¹ norm over time harmonics, N(h) = Σ_k (‖h_k‖² + ‖∇h_k‖² + ‖Δh_k‖²)^{1/2}. The harmonics of a product are convolutions, so
 ‖P(h·∇h)‖_{ℓ¹L²} ≤ Σ‖h_j‖_∞ · Σ‖ω_l‖ ≤ (2π)^{-1/2} N(h)².
**C ≤ 0.399.** No time derivative is needed in this term.

*Gaps.* (i) The lemma needs h = 0 on the whole boundary. That holds on the cylinder but not at the artificial cut r = 48, so it must be applied to the full exterior problem. (ii) The term δΩ·∂_t h does need a ∂_t weight. With the measured δΩ (37 per unit forcing in the slow mode) it is about 10 % of the terms below; it is not in the budget script.

## 3. ‖𝒜‖ re-measured: a mistake in 894
The dual norm must leave out the closure rows, but the (m = 0) flux row is a genuine Galerkin row. I had dropped it too. Test with one smooth swirl ring at r = 43: gain **24** with the row, **3465** without. The 1.1e5 of 894 and its "edge layer" were this error.

Corrected, with ‖∇ω‖ as the second-order part, converged to 4 digits:

| | value |
|---|---|
| ‖𝒜‖, all harmonics (ℓ²) | **5168** |
| forcing at k = 1 only: ℓ² / ℓ¹ size of response | 4995 / 8451 |
| share of the worst forcing (squared) in r > 45 | 51 % (m ≠ 0 trace rows still dropped) |
| k = 1 restricted to r < 45, same direction | ≈ 3.5e3 |
| **second singular value** | **971** (response: \|u\| 826, \|∇u\| 157, \|Δu\| 485) |

Explicit forcings (rings, on-axis blobs at x = −40, −20) give 17–380.

## 4. The slow mode U (response to the worst unit forcing w)
sup|U| = 473, sup|ω_U| = 556, ‖U ω_U‖ = 4.87e5, **⟨w, ω_U U^⊥⟩ = 4.7e3**. Relative to ‖ω_U‖² the last is 7.5e-4: the mode hardly feeds itself.

## 5. Two-mode budget (budget.py)
Write h = −𝒜F + aU + 𝒜(q − ⟨w,q⟩w), q = −Q(h), N(𝒜F) ≤ Y. Solve the monotone system for a = |⟨w,q⟩| and b = ‖q − ⟨w,q⟩w‖.

| | largest admissible Y (ℓ¹) |
|---|---|
| one ball, 1/(4C‖𝒜‖) | 7.4e-5 |
| two modes, every second-mode component set to 971 | **2.7e-4** |
| two modes, measured second mode | 4.0e-4 |

Y for grid g4: the distance g1 → g4 is 1.80e-3 in ℓ¹; scaled by the residual ratio 1.64/17.5 this is **≈ 1.7e-4** (scaled, not measured). One ball: fails by 2.3×. **Two modes: passes, margin 1.6–2.3.** That margin has to absorb the join, Γ, Z₀ on g4, and rounding.

The system mixes ℓ² gains for 𝒜 with ℓ¹ products. A proof needs the gains measured from ℓ¹ to ℓ¹, so the margin is indicative.

## 6. Practical note
Saved coordinates in the reduced basis are only valid at OPENBLAS_NUM_THREADS=1: the SVD bases change with the thread count. Check a stored norm before using them.

## Next
1. The coupling round on g4: δg_A, δg_B recorded separately, g supplied up to |m| = 240.
2. Γ as a low-rank factor, then the two modes with Γ included.
3. ℓ¹ gains, and the lemma on the full exterior domain.
