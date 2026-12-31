# 909 — Condition (A) for all fields, not only splines

**Status.** Lemmas 1–6 and K are proved below. The computation is in floating point. In it, **condition (A) holds for all fields on the whole exterior, with all time harmonics, using 35 functionals** (η = 0.3): by a finite computation for r < 10⁹ and by hand beyond. The complete run takes about 35 minutes on one processor core. §8 lists what is missing for a proof.

> **Later (30 Dec, see 916).** The structure of this document is used in the final proof: the multiplier, the form at a point, the cells, and the lemmas of §7 for the region far out. The computation has been done again in 916 with all errors bounded and with larger weights. One point is corrected in 922 §1 (7): Lemma 1 needs a flow whose vorticity has no jumps. The vorticity of the computed flow has jumps of the size 10⁻⁷ on the axis, so the multiplier is formed with a slightly smoothed flow.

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
| 1 < r < 48 | 21 at the wall, 5 from r = 14 on | 387 | 22 |
| 48 – 120 | 5 | 340 | 27 |
| 120 – 400 | 5, then 2, then 1 | 692 | 34 |
| 400 – 1,050 | 1 | 1,257 | 34 |
| 1,050 – 10⁹ | steady only | 6,571 | 34 |
| **whole region, with 35 functionals** | | 9,247 | **0** |

- **At most 34 dangerous directions exist among all fields.** A count in a spline space (harmonics up to 5, r < 10⁶, reserve measured as in 908) gives 34. So the cell bound loses nothing.
- The functionals are e_i(z) = ν∫χω_iω, where ω_i is the vorticity of the i-th mode of the spline space and χ a cut-off that ends at r = 10⁴. Weights β_i = 1.45(|λ_i| + 0.02) are enough. Leaving out any one of the 35 leaves a negative direction.
- The count is stable. With zero data at any of some 40 radii between 48 and 10⁹ no direction is left either.
- One functional needs extra weight: the deepest mode (λ = −15.8) has a steady tail along the wake that gets deeper as the domain grows. The value converges: the smallest eigenvalue that matters, for the domain r < R, is 0.024, 0.021, 0.011, 0.009, 0.007 for R = 2·10³, 10⁴, 10⁶, 5·10⁶, 10⁹. Its weight must be at least 1.3|λ|.
- For r > 1,000 the flow is the explicit wake of document 910, so the last row does not depend on any far computation.
- The table is for fields that vanish at r = 10⁹. §7 removes this restriction.
- Beyond r = 1,050 every oscillating harmonic is positive at each point: there ν|∇z|² + ε|𝓛z|² controls k²Ω²|z|²/(|U|²/ν + 1/ε), and the strain is smaller than that.

## 6. Checks
1. *The form.* Definition against pointwise form: 15–16 digits, for random flows and fields (`identity909.py`).
2. *The cell bound.* For random sums of plane waves, with all coupled harmonics, on 8 cells between r = 1.8 and 607: in all 87 tests the integral is above the bound. For fields that vary slowly over the cell the two agree to 0.01–2 % (`celltest.py`).
3. *Quadrature.* With 7 nodes per direction the cell matrices have a relative error of 3·10⁻³ of their positive part, with 9 nodes 2·10⁻⁵. The run above uses 7. The reserve δ, η is a hundred times larger than this error.
4. *Two counts from two sides.* The spline count is a lower bound for the number of negative directions, the cell count an upper bound. They agree.

One earlier version of the run had two cells near the wall where C̃ was not positive. The cause was ε = 0.1 at the wall: 2ε|S| must stay below 1 − η = 0.7, and |S| = 3.3 there. With ε = 0.06 all cells are good.

## 7. The far region r > R, by hand
Beyond R = 10⁹ no mesh is needed. The computation above is taken up to R with *free* data at r = R, and the region outside is estimated with free data as well.

**Setting.** For r > R the flow is steady, U = e₁ + u with u the explicit wake of document 910. At every point the oscillating harmonics form a positive block: it is that of the uniform stream up to relative errors of 10⁻⁵. So let ψ be steady. In the symmetry class ψ is odd in y. Write ε̂ = ε + ε₀ and φ = U·∇ψ, and

 a² = ν∫_{r>R}|∇²ψ|², b² = ∫_{r>R}ε̂|∇φ|².

**An exact divergence.** In the form of Lemma 1 the terms W∇^⊥(ε̂φ)·∇ψ and S₁₁ψ_y² are scale-invariant: they do not get smaller as r grows. But up to a divergence they are small. With F = ε̂φ and ∇^⊥F·∇ψ = F_yψ_x − F_xψ_y,

 W∇^⊥F·∇ψ + S₁₁ψ_y² = ∂_x(u₁ψ_y² − WFψ_y) + W F_yψ_x + W_xFψ_y + W Fψ_xy − 2u₁ψ_yψ_xy.

The gain is that ψ_y, which is only weakly controlled, no longer stands next to ∂_xφ. For any smooth χ(r) that vanishes near the wall, ∂_x(χ(u₁ψ_y² − WFψ_y)) integrates to zero over the whole exterior. I subtract it with χ = 0 for r < 10⁷ and χ = 1 for r > R. The transition region belongs to the cell computation.

**Lemma 4 (anisotropic Hardy inequality).** Let ρ² = x² + |y|^{10/3}. For every g ∈ H¹_loc(r ≥ R) with bounded support, with no condition at r = R,

 (∫_{r>R}ρ^{−1.2}g²)^{1/2} ≤ 5(∫_{r>R}r^{0.8}(∂_xg)²)^{1/2} + 3(∫_{r>R}(∂_yg)²)^{1/2}.

*Proof.* Take the vector field X = ρ^{−1.2}(x, 0.6y). With m = x²/ρ² one finds div X = ρ^{−1.2}[1 − 1.2m + 0.6(1 − 2(1−m))] = 0.4ρ^{−1.2}. X points out of the disc r < R, so ∫_{r>R}div(Xg²) ≤ 0, that is 0.4∫ρ^{−1.2}g² ≤ 2∫|g||X·∇g|. Since |x| ≤ r and |x| ≤ ρ, |X₁| ≤ r^{0.4}ρ^{−0.6}; since |y| ≤ ρ^{0.6}, |X₂| ≤ 0.6ρ^{−0.6}. Use Cauchy–Schwarz. ∎

This is the inequality that decides. The weight r^{0.8} is the growth of ε̂, and the wake |y| ≲ √x lies inside the region where ρ ≈ x.

**Lemma 5.** For every such ψ the part of the form on r > R, after subtracting the divergence and the reserve, is at least

 (0.48b² + 0.70a²) − (0.324b² + 0.395ab + 0.025a²) ≥ 0.089(a² + b²)  (R = 10⁹).

(For R = 10¹⁰ the constant is 0.29, for 10¹² it is 0.43.)

*Proof.*
1. φ is odd in y, so φ(θ)² ≤ min(θ,π−θ)∫φ_θ² and ∫φ² ≤ ∫φ_θ² on every half circle. The second bound and r²Δε̂ ≤ 0.6401ε̂ give ½∫Δε̂φ² ≤ 0.3201b². So the main part is (1 − δ − 0.3201)b² + (1 − η)a² = 0.48b² + 0.70a².
2. Let g = ψ_y. From φ_y = (1+u₁)ψ_xy + ∂_yu₁ψ_x + ∂_yu₂g + u₂ψ_yy and ε̂ ≥ 0.1657r^{0.8}: D := (∫r^{0.8}ψ_xy²)^{1/2} ≤ 2.457b plus terms with factors below 2·10⁻⁴. By Lemma 4, G := (∫ρ^{−1.2}g²)^{1/2} ≤ 5(D + 3a).
3. The perturbation consists of
   2∫|u₁||g||ψ_xy| ≤ 2 sup(|u₁|ρ^{0.6}r^{−0.4})·GD,
   ∫|∂_yu₁ + ∂_xu₂||ψ_x||g| ≤ K₂bG, K₂² = sup_r (r²/ε̂)∫_0^π(∂_yu₁ + ∂_xu₂)²ρ^{1.2}min(θ,π−θ)dθ,
   and of the terms with W, S₁₁ψ_x² and the viscous products, which are treated in the same way.
   In the wake |u₁| ≤ 2r^{−1/2}, so the first factor is 2r^{−0.3}. All others decay at least as fast as r^{−0.2} and are smaller.
4. `tail9.py` evaluates all constants from the explicit wake at r = R, 10R, …, 10⁶R. Each decreases along the sequence. The largest at R are 4.0·10⁻³ (u₁), 6.9·10⁻³ (K₂), 2.2·10⁻² (4ε̂|S|) and 2.1·10⁻³ (ε̂′). Inserting them gives the numbers in the lemma. ∎

**Translations.** Two fields are hardly seen by a and b: ψ = y in the wake, and ψ = y outside it. They are uniform translations of the fluid far away. With free data at R they are weakly negative directions. The outer region forbids them, because the field must return to zero there. The next lemma puts a number on that.

**Lemma 6.** For 0 < θ₁ < π/2 the part of the form on r > R is at least c(θ₁)ψ(R,θ₁)². For R = 10⁹: c·y₁² = 69 at θ₁ = 173/√R and 1,421 at θ₁ = 1.05, with y₁ = R sin θ₁. (For ψ = y this is the size of the term.)

*Proof.* Let X₀ ≥ R. Put S = min(y, y₁) for x < X₀ and S = y₁min(1, y/Y(x)), Y = y₁(x/X₀)^{0.6}, for x > X₀. The field σ = (S_y, −S_x) is divergence-free and has no flux through the axis. On the circle its flux density is ∂_θS = R cos θ for θ < θ₁ and 0 beyond. So

 |∫_0^{θ₁}ψ_y R cos θ dθ| = |∫_{r>R}σ·∇ψ_y| ≤ K₁^{1/2}D + K₂^{1/2}‖ψ_yy‖₂,

 K₁ = ∫S_y²r^{−0.8} ≤ y₁[5(X₀^{0.2} − (R cos θ₁)^{0.2}) + 2.5X₀^{0.2}], K₂ = ∫S_x² = 0.3y₁³/X₀.

The left side is ψ(R,θ₁) up to ∫_0^{θ₁}R sin θ ψ_x dθ, and that is small by the trace bound ∫_{r=R}φ² ≤ 2(R/ε̂(R))b². Insert this in Lemma 5 and optimise X₀. ∎

**The computation with free data at R** (`cell2.py`, then `final9.py`). The elimination up to R = 10⁹ again has 34 negative pivots. With the 35 functionals and free data two negative directions remain, the two translations. Adding 0.7 and 0.3 times the two terms of Lemma 6 removes both, and **no negative direction is left**. 40 % of these terms would be enough.

So (A) holds for *all* fields in 𝒟, up to rounding and quadrature.

(R should not be taken much larger. The ratio of ε̂ to ν is 10⁸ at R = 10¹⁰, and beyond that double precision no longer resolves the viscous part in the elimination.)

## 8. What is missing for a proof of (A)
1. *Rounding and quadrature.* Everything enters through finitely many cell matrices ∫p C̃^{-1}p^T. An upper bound for them is enough: for any symmetric polynomial matrix Y one has C̃^{-1} = 2Y − YC̃Y + (C̃^{-1}−Y)C̃(C̃^{-1}−Y), the first two terms integrate exactly, and the last is quadratically small if Y ≈ C̃^{-1}.
2. *Small parts of the flow.* The runs use the harmonics |l| ≤ 8 for r < 400, 3 for r < 1,050 and 1 beyond, and the flow before its last corrections (size 10⁻⁶). The neglected harmonics are below 5·10⁻⁶ in the speed for r < 48 and below 10⁻⁸ beyond r = 100. All this can be absorbed by the reserve.
3. *Independent check* of the lemmas and of the code.

## Files
`scripts/a909/`: `form.py` (pointwise form), `identity909.py`, `tailk.py` (Lemma K), `cell2.py` (cell bounds and elimination), `modefun.py` (functionals), `modes9.py` (modes and spline count), `celltest.py`, `flow.py` (flow at arbitrary points), `tail9.py` (Lemmas 5 and 6), `final9.py` (last step).
