# FSP_PRESSURE — Stokes pressure on the exterior of the unit disk; ‖W^{-p}‖ constants (item ff6-stokes-pressure)

This is pure mathematics. The only computation was a few seconds of sympy and mpmath. No MORNING_RUNS entry is proposed.

Setting: D = {|x|>1}, no-slip boundary condition, H is the space of solenoidal L² fields with zero normal trace, and A = −PΔ.
For v ∈ D(A) write f = Av = −Δv + ∇p_S. Here v = ∇^⊥ψ with ψ = ∂_rψ = 0 at r = 1, and ω = −Δψ (the sign is immaterial below).
Everything is split into angular modes e^{imθ} with k = |m|. The modes of f, v, ω and p are L²-orthogonal.

## 1. Pressure in terms of the wall vorticity [PROVED]
In 2D, −Δv = ±∇^⊥ω. Since f·n = 0 on Γ = {r=1}, ∇p_S is the gradient of the harmonic q with ∂_r q = ±∂_θω on Γ and ∇q ∈ L².
Write the wall vorticity of mode m as ω_m(1,θ) = w_m e^{imθ}. Then q_m = a r^{−k}e^{imθ} with |a| = |w_m|, and
  ‖∇p_m‖² = 2πk|w_m|².
- m = 0: ∇p_0 = 0.

## 2. Duality identity
Let φ = g(r)e^{imθ} with g(1) = 0, and let u = ∇^⊥φ ∈ H. Because ∇p ⊥ H, two integrations by parts give
  ∫ f·ū = ±∫_Γ ω ∂_nφ̄ − ∫ ω Δφ̄   (ψ = ∂ψ = 0 on Γ; compact ψ, then density in the graph norm).
If in addition Δ²φ = 0, the last term becomes ∫ψΔ²φ̄ = 0.

## 3. |m| ≥ 3: sharp homogeneous constant [PROVED]
Take g = r^{2−k} − r^{−k}. It is biharmonic, g(1) = 0, g′(1) = 2, and for k ≥ 3 it satisfies ∇φ ∈ L². Then 4π|w_m| ≤ ‖f_m‖‖∇φ‖.
The radial integral is closed form (sympy, exact): ∫_1^∞(g′² + k²g²/r²) r dr = 2/(k−2). Therefore
  **‖∇p_m‖ ≤ C_m‖Av_m‖,  C_m = √(k / (2(k−2))),**
which is decreasing in k: C_3 = √(3/2) = 1.2248, C_4 = 1, C_∞ = 1/√2.
u is the Riesz representer of f ↦ w_m, so C_m is sharp.
**On fields with no |m| = 1, 2 content: C_S = √(3/2).**

## 4. |m| = 1, 2: NO homogeneous bound exists [PROVED — this corrects FFT_TAIL §2.1]
Take m = 1 and Φ = 2r log r − r + 1/r, the Stokes-paradox profile, with Φ(1) = Φ′(1) = 0 and Δ²Φ = 0.
Its vorticity is c·r^{−1}e^{iθ}, which is harmonic, so −Δv = ±∇^⊥ω = ∇q̃ is a pure gradient in D.
Cut it off: ψ_R = χ(r/R)Φ.
- ‖Av_R‖ ≤ ‖−Δv_R + ∇q̃‖ = O(log R / R) → 0.
- ‖∇p_R‖ → ‖∇q̃‖ > 0.
So C_S = ∞.
In general: A is self-adjoint and injective, so its range is dense. If f ↦ w_m were bounded, it would have a representer ∇^⊥φ with Δ²φ = 0, φ(1) = 0, ∂_rφ(1) ≠ 0 and ∇φ ∈ L². The decaying biharmonic modes are r^{−k}, together with r^{2−k} only when k ≥ 3, so no such φ exists for k = 1, 2 (for k = 2, ∇(1·e^{2iθ}) ~ 1/r is not in L²).
**Consequence:** the step "‖∇ω‖ ≤ ‖Av‖ + C_S‖Av‖" in FFT_TAIL §2.1 is false as stated. It needs a lower-order term.

## 5. Inhomogeneous bound valid for all m [PROVED up to float quadrature]
Keep the ωΔφ term in §2 and use ‖ω‖ = ‖∇v‖ (FFT_TAIL §2.1). With any g such that g(1) = 0 and g′(1) = 2:
  ‖∇p_m‖ ≤ (√k/2)(√N1‖Av_m‖ + √N2‖∇v_m‖),  N1 = ∫(g′² + k²g²/r²) r dr,  N2 = ∫(g″ + g′/r − k²g/r²)² r dr.
With g = 2(r−1)e^{−λ(r−1)} (elementary integrals; the values below are mpmath floats, not yet outward-rounded):

| k | λ | a_k (‖Av‖) | b_k (‖∇v‖) |
|---|---|---|---|
| 1 | 0.5 | 1.264 | 0.874 |
| 1 | 1 | 0.697 | 1.060 |
| 1 | 2 | 0.418 | 1.474 |
| 2 | 1 | 1.281 | 2.183 |
| 2 | 2 | 0.681 | 2.383 |

Combining the modes by orthogonality and the ℓ² triangle inequality, with λ = 1 for k = 1, 2 and §3 for k ≥ 3:
  **‖∇p_S‖ ≤ 1.29‖Av‖ + 2.19‖∇v‖**  (hence ‖∇ω‖ ≤ 2.29‖Av‖ + 2.19‖∇v‖).
The ‖∇v‖ term is controlled by the tail H¹ norm, which is already in X_tail. To finish rigorously, the N1 and N2 values for k = 1, 2 must be done in closed form (exponential integrals; hand algebra only).

## 6. ‖W^{−p}‖_{L²(|x|>1)}, with W = √(1+r)·√(1+r−x₁) [PROVED, closed form]
The angular integrals are ∫dθ/(b − r cosθ)² = 2πb/(b²−r²)^{3/2} and ∫dθ/(b − r cosθ)³ = π(2b² + r²)/(b²−r²)^{5/2}, with b = 1+r and b² − r² = 1 + 2r.
After the substitution u = √(1+2r) the integrands are rational:
- ‖W^{−2}‖² = 2π(π − √3)/3 = 2.952138 → **‖W^{−2}‖ = 1.718179 ≤ 1.7182.** Agrees with the float 1.72.
- ‖W^{−3}‖² = π(331√3 − 180π)/72 = 0.341305 → **‖W^{−3}‖ = 0.584213 ≤ 0.5843.** Agrees with the float 0.584. A 2D mpmath quadrature gives 0.58421334 independently.
- A crude one-line bound for p = 2 (drop r/(1+r) ≤ 1): ‖W^{−2}‖ ≤ (2π/√3)^{1/2} = 1.905.
Caveat: 331√3 − 180π cancels 573.3 − 565.5, so a rigorous decimal needs about 6 digits of √3 and π. The value 0.5843 is safe.

## Status
- VERIFIED: §1, §3 (C_m = √(k/(2(k−2))), sharp), §4 (counterexample: no homogeneous C_S), §6 closed forms.
- ESTIMATED (float quadrature): the a_k and b_k in §5. The closed forms are pending and need only hand integration.
- FFT_TAIL §2.1 must replace the homogeneous graph term with ‖∇ω‖ ≤ 2.29‖Av‖ + 2.19‖∇v‖, or remove the |m| = 1, 2 modes.
