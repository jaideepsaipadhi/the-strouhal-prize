# 909 — Condition (A) for all fields, not only splines

**Status.** Lemmas 1–3 and K are proved below. The computation is in floating point. In it, **condition (A) holds for every field supported in r < 10⁶, with all time harmonics, using 35 functionals** (η = 0.3). The complete run takes 27 minutes on one processor core. §8 lists what is missing for a proof.

## 1. What this does
908 reduced the problem to one inequality. Its largest gap was condition (A): the lower bound

⟨L*z, Jz⟩ + Σβ_ie_i(z)² ≥ ‖z‖_+²

had been checked for spline fields only. A proof needs it for every divergence-free no-slip field, with all time harmonics and on the whole exterior.

This document closes that gap by a finite computation with a rigorous direction of inequality. The idea: cut the plane into cells. On each cell compute the exact minimum of the quadratic form over *all* functions with prescribed polynomial moments. The moments are linear functions of a few numbers per cell edge, and neighbouring cells share them. What is left is a finite matrix that bounds the form from below for every field.

## 2. The multiplier, and the form at one point
Notation as in 907 and 908: U is the computed flow (period 2π/Ω, at rest on the wall r = 1), S its strain, W its vorticity, D_t = ∂_t + U·∇. A divergence-free no-slip field is z = ∇^⊥ψ, normalised by **ψ = 0 on the wall**. Then ψ is a function of time alone far out; it is nonzero there if z has net swirl. Harmonics in time are indexed by k.

The multiplier used here is

  Jz = z + 𝓗z − T∇^⊥(ε D_tTψ) − P₀∇^⊥(ε₀ D_tP₀ψ),

- (𝓗z)_k = −i sgn(k) γ_k z_k with γ_k ≥ 0, zero for |k| ≤ 2 and at most 0.7. It handles high harmonics.
- T multiplies the harmonic k by τ_k, and τ_k = 0 for |k| > 5. So the part of 907 (Lemma M) acts on low harmonics only.
- ε(r) is 0.06 at the wall, 4.25 for r ≥ 120 and constant from there on.
- P₀ is the projection on the steady harmonic, and ε₀(r) = 20(q^{0.8} − 1 − 0.8 ln q), q = r/400, for r > 400, zero for r < 400. This term controls the far steady wake. A growth faster than r^{2/3} is needed there for the nonlinear part (908, §6), and slower than r is better: with ε₀ ~ r a new negative direction appears at r ~ 10⁵, with r^{0.8} none does.

The norm on the right of (A) is

‖z‖_+² = ην‖∇z‖² + C₀Σ_{k≠0}‖z_k‖² + δ∫ε|𝓛z_T|² + δ∫ε₀|𝓛z₀|²,  𝓛z = D_tz − z·∇U,

with η = 0.3, C₀ = 0.002, δ = 0.2. In 908 the last terms had D_tz − Sz instead of 𝓛z. That choice is bad far out: for a constant z it costs δ∫ε₀|Sz|², which adds up over the length of the wake and creates a spurious negative direction beyond r ~ 10⁵. With 𝓛z = ∇^⊥(D_tψ) there is no such loss.

**Lemma 1.** Jz is divergence-free, vanishes on the wall and has compact support if z has. For the third term write φ = D_t(Tψ), z_T = Tz, G = D_tz_T − Sz_T. Then

⟨L*z, z + 𝓗z − T∇^⊥(εφ)⟩ = ν‖∇z‖² + ∫z·Sz + Σγ_k|k|Ω‖z_k‖² + ⟨−U·∇z + (∇U)ᵀz, 𝓗z⟩
 + ∫ε(|G|² − ¼W²|z_T|²) − ½∫Δε φ² + ∫Wφ ∇^⊥ε·∇ψ_T
 − ν∫Δψ_T{2εS:∇²ψ_T − ε∇^⊥W·∇ψ_T + 2∇ε·∇φ + φΔε} + ½ν∫(U·∇ε)(Δψ_T)²
 − ⟨[T, −U·∇ + (∇U)ᵀ]z, ∇^⊥(εφ)⟩,

and the fourth term adds the same expressions with (T,ε) replaced by (P₀,ε₀).

*Proof.*
1. On the wall U = 0 and ψ = ∇ψ = 0, so φ = 0 and ∇φ = 0 there. Far out ψ depends on t only and ε is constant, so ∇^⊥(εφ) = 0. P₀ψ vanishes far out. This gives the first sentence.
2. 𝓗 is antisymmetric and commutes with ∇, so ⟨−νΔz, 𝓗z⟩ = 0. ⟨−∂_tz, 𝓗z⟩ = Σγ_k|k|Ω‖z_k‖².
3. T is symmetric, so the third part of J contributes −⟨TL*z, ∇^⊥(εφ)⟩, and TL*z = L*z_T + [T, −U·∇ + (∇U)ᵀ]z.
4. For z_T alone use ∇^⊥φ = 𝓛z_T = D_tz_T − z_T·∇U (Lemma M). With (∇U)ᵀz = (S−A)z and z·∇U = (S+A)z, the inertial part times ε𝓛z_T is ε(|G|² − ¼W²|z_T|²) at every point.
   The part with φ∇^⊥ε is ∫φ∇ε·∇φ + ∫Wφ∇^⊥ε·∇ψ_T, because D_tz_T − (S−A)z_T = ∇^⊥φ + W∇ψ_T. Integrate the first by parts.
5. The viscous part is −ν∫Δψ_T Δ(εφ), with Δφ = D_tΔψ_T − ∇^⊥W·∇ψ_T + 2S:∇²ψ_T. The term with D_tΔψ_T integrates to ½ν∫(U·∇ε)(Δψ_T)². ∎

`identity909.py` evaluates both sides for random flows and fields, by spectral differentiation from the definition on one side and from the pointwise form (`form.py`) on the other. They agree to 15–16 digits, including net swirl and the second multiplier.

What matters: in the variables ρ = ln r, θ the form is an integral of u^T C(x) u over dρdθ, where u = (ψ_ρρ, ψ_ρθ, ψ_θθ, ψ_ρ, ψ_θ, ψ) and C(x) is a symmetric matrix acting on the time functions. No derivatives of higher order occur, and ψ itself enters only where ε is not constant and only for |k| ≤ 5.

## 3. All high harmonics at once
**Pointwise elimination.** At each point split u = (u_low, u_high) at |k| = K₁. Wherever the block of C on (ψ_ρρ,…,ψ_θ)_high is positive, u_high can be eliminated at that point, before any mesh is chosen. This is allowed because ψ_high does not occur (τ_k = 0 there, or ε is constant). K₁ depends on r: 21 at the wall, 11 at r = 2, 6 at r = 14, 5 up to r = 120, 2 up to 250, 1 up to 1,050. Beyond that every oscillating harmonic is eliminated at the point, and only the steady one is left.

The block still has infinitely many harmonics. The next lemma cuts it at a finite K.

**Lemma K.** Let U_l, S_l, (∇U)_l be the complex time harmonics of the flow at the point x, l = 1,…,L, and |U|, |S|, |∇U| the maxima over time. Put G = (1−η)ν. Let z_b collect the harmonics |k| > K and z_{(l)} those with K − l < |k| ≤ K. For any positive numbers p_l, t_l, q_l, ϱ with t = Σt_l < 1, the part of the form at x that contains z_b is at least

 −Σ_l p_l‖∇z_{(l)}‖² − Σ_l(q_l + |U_l|²γ_K²/(4t_lG))‖z_{(l)}‖²,

provided for all k > K

 d_k = γ_kkΩ − C₀ − |S| − ½ϱ|∇U| − Σ_l a_l²/(2q_l) − γ_k²{|U|²/(4(1−t)G) + Σ_l|U_l|²/(4p_l) + |∇U|/(2ϱ) + Σ_l|(∇U)_l|²/(2q_l)} ≥ 0,  a_l = 2|S_l| + γ_K|(∇U)_l|.

*Proof.* All norms are L² in time at the point x.
1. The part quadratic in z_b is at least G‖∇z_b‖² − |U|‖∇z_b‖‖𝓗z_b‖ + Σγ_kkΩ|z_k|² − (C₀ + |S|)‖z_b‖² − |∇U|‖z_b‖‖𝓗z_b‖.
2. Harmonic l of the flow connects z_b only to z_{(l)}, and multiplication by it has norm at most its amplitude. So the mixed part is at least −Σ_l{|U_l|(‖∇z_{(l)}‖‖𝓗z_b‖ + ‖∇z_b‖γ_K‖z_{(l)}‖) + a_l‖z_{(l)}‖‖z_b‖ + |(∇U)_l|‖z_{(l)}‖‖𝓗z_b‖}.
3. Apply 2ab ≤ λa² + b²/λ to every product, with the weights in the statement, and collect the coefficient of |z_k|². ∎

The price is paid by the highest harmonics that are kept, where the form has room. In numbers (`tailk.py`): K = 31 at the wall, 18 at r = 2.5, 14 for r > 9.5 is enough, d_k ≥ 0.05γ_kkΩ everywhere, and the form of the low harmonics loses less than 10⁻⁴ of its viscous part. **So all time harmonics are covered, at no cost.** The reason is the choice of 𝓗: γ_kkΩ grows linearly in k and beats everything else.

## 4. The optimal cell bound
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

**Lemma 3.** Add the bounds of Lemma 2 over all cells. The result is a quadratic form F in the shared data. If F has at most n negative directions, so has Q(z) = ⟨L*z,Jz⟩ − ‖z‖_+². If F + Σβ_ie_i² ≥ 0, where the e_i enter the cell minimisation as linear terms, then (A) holds for all z ∈ 𝒟 supported in the region covered by the cells.

*Proof.* The data are linear in z, and Q(z) is at least F(data of z). Harmonics that are not carried beyond a radius end there with free data, which only lowers the bound. ∎

## 5. Result
The matrix F is eliminated strip by strip from the cylinder outwards. Its negative pivots are counted, and the functionals are carried along as a border (`cell2.py`, degree s = 3).

| region | harmonics coupled | cells | negative directions so far, at most |
|---|---|---|---|
| 1 < r < 48 | 21 at the wall, 5 at r = 14 | 387 | 22 |
| 48 – 120 | 5 | 340 | 27 |
| 120 – 400 | 5, then 2, then 1 | 692 | 34 |
| 400 – 1,050 | 1 | 1,257 | 34 |
| 1,050 – 10⁶ | steady only | 3,432 | 34 |
| **whole region, with 35 functionals** | | 6,108 | **0** |

- **At most 34 dangerous directions exist among all fields.** The same count in a spline space (harmonics up to 5, r < 10⁶) gives SPLINECOUNT, so the cell bound loses nothing in the count.
- The functionals are e_i(z) = ν∫χω_iω, where ω_i is the vorticity of the i-th mode of the spline space and χ a cut-off that ends at r = 10⁴. Weights β_i = 1.45(|λ_i| + 0.02) are enough. Leaving out any one of the 35 leaves a negative direction.
- The count is stable. On r < 48, 120, 400, 1,050, 2,000, 5,000, 20,000 with zero data at the end, no direction is left either.
- One functional needs extra weight: the deepest mode (λ = −15.8) has a steady tail along the wake that gets deeper as the domain grows. Its weight must be at least 1.3|λ|.
- Beyond r = 1,050 every oscillating harmonic is positive at each point: there ν|∇z|² + ε|𝓛z|² controls k²Ω²|z|²/(|U|²/ν + 1/ε), and the strain is smaller than that.

## 6. Checks
1. *The form.* Definition against pointwise form: 15–16 digits, for random flows and fields (`identity909.py`).
2. *The cell bound.* For random sums of plane waves, with all coupled harmonics, on 8 cells between r = 1.8 and 607: in all 87 tests the integral is above the bound. For fields that vary slowly over the cell the two agree to 0.01–2 % (`celltest.py`).
3. *Quadrature.* With 7 nodes per direction the cell matrices have a relative error of 3·10⁻³ of their positive part, with 9 nodes 2·10⁻⁵. The run above uses 7. The reserve δ, η is a hundred times larger than this error.
4. *Two counts from two sides.* The spline count is a lower bound for the number of negative directions, the cell count an upper bound. They agree.

One earlier version of the run had two cells near the wall where C̃ was not positive. The cause was ε = 0.1 at the wall: 2ε|S| must stay below 1 − η = 0.7, and |S| = 3.3 there. With ε = 0.06 all cells are good.
