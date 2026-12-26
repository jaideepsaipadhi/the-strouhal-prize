# 909 — Condition (A) for all fields, not only splines

DRAFT (numbers being filled in)

## 1. What this does
908 reduced the problem to one inequality. Its largest gap was condition (A): the lower bound

⟨L*z, Jz⟩ + Σβ_ie_i(z)² ≥ ‖z‖_+²

had been checked for spline fields only. A proof needs it for every divergence-free no-slip field, with all time harmonics and on the whole exterior.

This document closes that gap by a finite computation with a rigorous direction of inequality. The idea: cut the plane into cells. On each cell compute the exact minimum of the quadratic form over *all* functions with prescribed polynomial moments. The moments are linear functions of a few numbers per cell edge, and neighbouring cells share them. What is left is a finite matrix that bounds the form from below for every field.

## 2. The multiplier, and the form at one point
Notation as in 907 and 908: U is the computed flow (period T, at rest on the wall r = 1), S its strain, W its vorticity, D_t = ∂_t + U·∇. A divergence-free no-slip field is z = ∇^⊥ψ, normalised by **ψ = 0 on the wall**. Then ψ is a function of time alone far out; it is nonzero there if z has net swirl. Harmonics in time are indexed by k.

The multiplier used here is

  Jz = z + 𝓗z − T∇^⊥(ε D_t Tψ),

- (𝓗z)_k = −i sgn(k) γ_k z_k with numbers γ_k ≥ 0, zero for |k| ≤ 2. It handles high harmonics.
- T multiplies the harmonic k by τ_k, and τ_k = 0 for |k| > 5. So the part of 907 (Lemma M) acts on low harmonics only.
- ε(r) ≥ 0 is C^{1,1} and constant for r ≥ 120.

**Lemma 1.** Jz is divergence-free, vanishes on the wall and has compact support if z has. Write φ = D_t(Tψ), z_T = Tz, G = D_tz_T − Sz_T. Then

⟨L*z, Jz⟩ = ν‖∇z‖² + ∫z·Sz + Σγ_k|k|Ω‖z_k‖² + ⟨−U·∇z + (∇U)ᵀz, 𝓗z⟩
 + ∫ε(|G|² − ¼W²|z_T|²) − ½∫Δε φ² + ∫Wφ ∇^⊥ε·∇ψ_T
 − ν∫Δψ_T{2εS:∇²ψ_T − ε∇^⊥W·∇ψ_T + 2∇ε·∇φ + φΔε} + ½ν∫(U·∇ε)(Δψ_T)²
 − ⟨[T, −U·∇ + (∇U)ᵀ]z, ∇^⊥(εφ)⟩.

*Proof.*
1. On the wall U = 0 and ψ = ∇ψ = 0, so φ = 0 and ∇φ = 0 there. Far out ψ depends on t only and ε is constant, so ∇^⊥(εφ) = 0. This gives the first sentence.
2. 𝓗 is antisymmetric and commutes with ∇, so ⟨−νΔz, 𝓗z⟩ = 0. ⟨−∂_tz, 𝓗z⟩ = Σγ_k|k|Ω‖z_k‖².
3. T is symmetric, so the last part of J contributes −⟨TL*z, ∇^⊥(εφ)⟩, and TL*z = L*z_T + [T, −U·∇ + (∇U)ᵀ]z.
4. For z_T alone use ∇^⊥φ = 𝓛z_T = D_tz_T − z_T·∇U (Lemma M). With (∇U)ᵀz = (S−A)z and z·∇U = (S+A)z, the inertial part times ε𝓛z_T is ε(|G|² − ¼W²|z_T|²) at every point.
   The part with φ∇^⊥ε is ∫φ∇ε·∇φ + ∫Wφ∇^⊥ε·∇ψ_T, because D_tz_T − (S−A)z_T = ∇^⊥φ + W∇ψ_T. Integrate the first by parts.
5. The viscous part is −ν∫Δψ_T Δ(εφ), with Δφ = D_tΔψ_T − ∇^⊥W·∇ψ_T + 2S:∇²ψ_T. The term with D_tΔψ_T integrates to ½ν∫(U·∇ε)(Δψ_T)². ∎

`identity909.py` evaluates both sides for random flows and fields, by spectral differentiation from the definition on one side and from the pointwise form (`form.py`) on the other. They agree to 15–16 digits, including net swirl.

What matters: in the variables ρ = ln r, θ the form is an integral of u^T C(x) u over dρdθ, where u = (ψ_ρρ, ψ_ρθ, ψ_θθ, ψ_ρ, ψ_θ, ψ) and C(x) is a symmetric matrix acting on the time functions. No derivatives of higher order occur, and ψ itself enters only where ε is not constant and only for |k| ≤ 5.

## 3. The optimal cell bound
Let 𝒯 be a rectangle in (ρ,θ) with sides h₁, h₂. Π_{ij} is the L² projection onto polynomials of degree ≤ i in ρ and ≤ j in θ, and γ_q = 1/(2√((q+1)(q+2))). Fix s (here s = 3).

**The moments.** Let m be the vector of the projections
Π_{s+2,s}ψ_ρρ, Π_{s+1,s+1}ψ_ρθ, Π_{s,s+2}ψ_θθ, Π_{s+1,s}ψ_ρ, Π_{s,s+1}ψ_θ, Π_{s,s}ψ.
Integration by parts shows that m is a linear function, with explicit matrix, of the following data: the moments of ψ up to degree s inside 𝒯, the moments up to degree s of ψ and ∂_nψ on the four sides, and the four corner values. All of them are defined for ψ ∈ H².

**The inequalities.** From Lemma H.1 of 908:

- (I1) ‖(1−Π_{s+1,s})ψ_ρ‖² ≤ γ_{s+1}²h₁²(‖ψ_ρρ‖² − ‖Π_{s,s}ψ_ρρ‖²) + γ_s²h₂²(‖ψ_ρθ‖² − ‖Π_{s+1,s−1}ψ_ρθ‖²), and the same for ψ_θ with the variables exchanged;
- (I2) ‖(1−Π_{s,s})ψ‖² ≤ γ_s²h₁²(‖ψ_ρ‖² − ‖Π_{s−1,s}ψ_ρ‖²) + γ_s²h₂²(‖ψ_θ‖² − ‖Π_{s,s−1}ψ_θ‖²);
- (I3) ‖(1−Π_{q,q})φ‖² ≤ γ_q²(h₁²‖φ_ρ‖² + h₂²‖φ_θ‖²).

Multiply them by penalties Θ₁, Θ₂, Θ_ψ, Θ_φ ≥ 0 and add. The full norms change C(x) to

C̃ = C + Θ₁|ψ_ρ|² + Θ₂|ψ_θ|² + Θ_ψ|ψ|² + Θ_φ(|φ|² − γ_q²h₁²|φ_ρ|² − γ_q²h₂²|φ_θ|²) − (price in ψ_ρρ, ψ_ρθ, ψ_θθ, ψ_ρ, ψ_θ),

still a quadratic form at each point. The projected norms are quadratic forms P(m) in the moments, and Θ_φ‖Π_{q,q}φ‖².

**Lemma 2.** Suppose C̃(x) > 0 on 𝒯. Let p_j be the polynomials that define m, and 𝓖 = ∫_𝒯 p C̃^{-1} p^T their Gram matrix in the metric C̃^{-1}. Then for every ψ ∈ H²

  ∫_𝒯 u^T C u ≥ m^T𝓖^{-1}m − w^T(Θ_φ^{-1} − Σ)^{-1}w + P(m),

where w and Σ are the conditional mean and covariance of the moments of φ given m in the same metric, provided Σ < Θ_φ^{-1}.

*Proof.* By (I1)–(I3) the left side is at least ∫u^TC̃u − Θ_φ‖Π_{q,q}φ‖² + P(m). Now minimise over *all* u ∈ L²(𝒯) with moments m, forgetting that u consists of derivatives of one function. Without the φ-term the minimiser is u = C̃^{-1}p^T𝓖^{-1}m and the minimum is m^T𝓖^{-1}m. With it, minimise also over the moments of φ, which are linear in u; this is a finite-dimensional completion of squares. ∎

The bound is sharp in the sense that nothing is lost when C is constant on the cell. No constants have to be chosen by hand, apart from the penalties, and any choice with C̃ > 0 is allowed.

The φ-penalty (I3) is what makes large cells possible where ε varies: it is paid by ε|G|², not by viscosity.

**High harmonics.** At each point split u = (u_low, u_high) at |k| = K₁. Wherever the block of C on the fields (ψ_ρρ,…,ψ_θ)_high is positive, u_high can be eliminated at that point, before any cell is looked at. This is allowed because ψ_high does not occur (τ_k = 0 there, or ε is constant). K₁ depends on r: 21 at the wall, 6 at r = 14, 5 up to r = 120, then 2 and 1.

**Lemma 3.** Add the bounds of Lemma 2 over all cells. The result is a quadratic form F in the shared data. If F has at most n negative directions, so has ⟨L*z,Jz⟩ − (reserves). If F + Σβ_ie_i² ≥ 0, where the e_i enter the cell minimisation as linear terms, then (A) holds for all z ∈ 𝒟.

*Proof.* The data are linear in z, and the form at z is at least F(data of z). Harmonics that are not carried beyond a radius end there with free data, which only lowers the bound. ∎
