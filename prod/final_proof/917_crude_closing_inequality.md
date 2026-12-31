# 917 — The closing inequality with guaranteed constants

**Status.** Lemmas 1–17 are proved by hand. Every constant is an upper bound. With the results of 914, 915 and 916 **the closing inequality holds: 4b‖F(ū)‖ ≤ 0.745 < 1** (§8). The programs have not been checked by a second person. The forms of §4 have been computed again by a second program (920). It found a wrong factor in the evaluation of b; the numbers in §8 are the corrected ones (before: 0.732).

> **Later (30 Dec, see 922 and the paper).** Lemmas 1–8, 10, 11, 13–17 are used as they stand here. Lemma 9.2 and Lemma 12 had gaps: the force H started inside the box, one integral had been estimated in the wrong order, and the forces beyond R₂ had been treated like forces in the box. All of this is repaired in 922. The result is even a little better: **b ≤ 8.77·10⁵ and 4b‖F(ū)‖ ≤ 0.716.** The numbers of §8 below belong to the version before the repair.
>
> **Also (30 Dec, see 923 §3 (5)).** In Lemma 10 the last term with o_F in F₁ must be 2^{3/2}o_Fj₂ and not 2o_Fj₂, because the L² norms of two functions are added there. This changes b by less than 0.03 per cent, and the bound 8.77·10⁵ stays.

## 1. What this document does
The closing inequality of 912 had about 25 constants, all of them floating-point numbers. Here it is proved again so that every constant is either estimated by hand, or follows from a quadratic form that is shown to be positive with the cells of 916.

Three things make this possible.
- The largest term of 912, b_XX, was computed on a test space, so it was only a lower bound, and in the wrong norm. Now it is estimated by hand (Lemma 2).
- The parts of the nonlinear term act on different parts of the test field: on its gradient, on its oscillating part, on its steady part. So they add like the sides of a right triangle and not like numbers (Lemma 1). This gains a factor of about two.
- All constants of the abstract part are bounds of quadratic forms by ‖z‖_+². Many of them can be shown at the same time: it is enough that ‖z‖_+² − Σ_jq_j(z)/t_j is nonnegative (§4).

After that the constants may be crude. Most of the t_j are 3 to 6 times larger than the computed values, and the inequality still closes.

**Notation** as in 912. The force f has norm 1, z is the abstract element, y = ‖z‖_+ ≤ 1, s = (y(1−y))^{1/2}, v = Jz, w = v + 2Xc with Xc = Σβ_i^{1/2}c_ix_i and |c| ≤ s. The change of the frequency is 2δ(c), δ(c) = Σβ_i^{1/2}c_id_i. A tilde marks the oscillating part, the index s the steady part; v_s = (a,b) = (χ_y,−χ_x). The quadratic term is

 N(σ) = −⟨w⊗w,∇σ⟩ − 2δ(c)⟨w,∂_τσ⟩ (σ a test field).

‖σ‖_W² = ην‖∇σ‖² + C₀‖σ̃‖². G is a bound of ‖∇v‖₂, and y² splits into the parts of the reserve.

## 2. How the terms add
**Lemma 1.** Let N(σ) = ⟨T,∇σ⟩ + ⟨h,σ̃⟩. Then |N(σ)| ≤ (‖T_*‖₂²/(2ην) + ‖h‖₂²/C₀)^{1/2}‖σ‖_W, where T_* is the symmetric trace-free part of T. If T = T_s + T̃ is split into its steady and its oscillating part, then ‖T_*‖₂² is the sum of the two squares. If T = Σθ_iT with functions θ_i ≥ 0, Σθ_i = 1, then ‖T‖₂² = Σ‖θ_i^{1/2}T‖₂².

*Proof.* Only the strain e(σ) sees T, and ‖e(σ)‖₂² = ½‖∇σ‖₂². So |⟨T,∇σ⟩| ≤ 2^{−1/2}‖T_*‖₂‖∇σ‖₂. The rest is the Cauchy–Schwarz inequality; the steady and the oscillating part of ∇σ are orthogonal. ∎

For a product u⊗v + v⊗u in two dimensions |T_*| = 2^{1/2}|u||v|, and for v⊗v it is 2^{−1/2}|v|². So the bound for ⟨u⊗v + v⊗u,∇σ⟩ is (ην)^{−1/2}‖|u||v|‖₂, and for ⟨v⊗v,∇σ⟩ it is (4ην)^{−1/2}‖v‖₄².

## 3. The explicit part
**Lemma 2.** The part of N with Xc twice is a tensor with bound 4s²(4ην)^{−1/2}ζ₄² and a force h with bound 4s²C₀^{−1/2}D₂, where ‖Xc‖₄ ≤ ζ₄|c| and |δ(c)|‖∂_τXc‖₂ ≤ D₂|c|².

**Lemma 3 (all directions at once).** Let O be an orthogonal 35 × 35 matrix, y_a = Σ_iO_aiβ_i^{1/2}x_i, and A_1 = ‖y_1‖₄, A_2 = ‖y_2‖₄, A_3 = ‖(Σ_{a≥3}|y_a|²)^{1/2}‖₄. Then ‖Xc‖₄² ≤ (A_1² + A_2² + A_3²)|c|².

*Proof.* Xc = Σ(Oc)_ay_a. Use the triangle inequality and Cauchy–Schwarz, first in the sum over a ≥ 3 at each point, then in the three parts. ∎

Two directions dominate: the L² norms of the y_a are 1,336, 332, 44, 16, … The first one is the slowly decaying amplitude of the vortex street. Its frequency change is 6.68, all others together have 0.27.

**The functionals.** e_i(z) = ∫L_iω(z), L_i = νχω_i.

**Lemma 4.** Let N₀, N₁, N₂, N₃ be the square roots of the largest eigenvalues of the Gram matrices (with the factors β^{1/2}) of L_i, ε^{1/2}∇L_i, ∂_rL_i and, for the steady part on r > 400, of (r/400)^{0.4}∇L_i. Put E = N₀(ην)^{−1/2}.
(i) Σc_iβ_i^{1/2}e_i has at most the norm E|c| in the dual of W.
(ii) |Σc_iβ_i^{1/2}e_i(Jz)| ≤ C_e|c|‖z‖_+ with C_e² = (1+γ²)E² + δ^{−1}(N₁ + 69^{1/2}N₂)² + δ^{−1}(20^{1/2} + 25.6^{1/2})²N₃².

*Proof.* (i) ‖ω(z)‖₂ = ‖∇z‖₂ because z = 0 on the wall. (ii) Jz = z + 𝓗z − ∇^⊥h with h = Tεφ_T + ε₀φ₀. φ_T and φ₀ and their gradients vanish on the wall, so ∫L_iΔh = −∫∇L_i·∇h. Here ∇(εφ) = ε∇φ + φ∇ε, and ∫ε′²φ² ≤ 69∫ε|∂_rφ|² (the inequality of Lemma 16). For ε₀ put v = r/400. Then ε₀ ≤ 20v^{0.8} and (rε₀′)² ≤ 25.6v^{0.8}ε₀: with w = v^{0.8} this says (w−1)² ≤ 2w(w − 1 − ln w), and the derivative of the difference is 2(w − 1 − ln w) ≥ 0. Since φ₀ vanishes on the axis, ∫φ₀²dθ ≤ ∫(∂_θφ₀)²dθ on each half circle, so ‖ε₀^{1/2}φ₀/r‖₂ ≤ ‖ε₀^{1/2}∇φ₀‖₂. The three parts of ‖z‖_+² that are used are different, so the squares add. ∎

**The numbers.** `xn17.py` computes the norms of the y_a, for O = the eigenvectors of their Gram matrix. On each cell of the common mesh the derivatives of the stream functions are polynomials times known functions. So the error of the interpolation at 8 × 8 Gauss points is bounded as in 914, Lemma 2, with the ellipse that is best for the cell. For a product f = |y|² this gives

 ‖f‖₂ ≤ (Gauss sum of f²)^{1/2} + (Σ|cell|·(interpolation error)²)^{1/2},

because a Gauss rule with 8 points is exact for the square of the interpolant. In time 48 points are exact, since f² has the degree 44. The maximum over the time is bounded with the second derivative, whose size follows from the amplitudes. The errors are below 10⁻⁶ of the values. Beyond r = 12,441 only the steady part is left, apart from potential tails below 10⁻⁶; it is computed in the same way up to r = 2·10¹¹. The explicit part of the x_i is switched on around r = 3·10⁹; for r < 1.8·10⁸ it is below 10⁻³⁰. It is the derivative of the explicit wake with respect to its strength, and `xfar17.py` bounds it for all r at once, like `maj17.py` below.

| | bound |
|---|---|
| A₁, A₂, A₃ | 213.2, 81.4, 5.2 |
| ζ₄ | **228.2** |
| D = (Σβ_id_i²)^{1/2} | 6.682 |
| ‖∂_τXc‖₂ | 518.8 |
| D₂ | **3,466** |
| sup M^{1/2} = sup ∣Xc∣ | **89.96** |
| r > 12,441: r^{1/2}∣X_s∣, r∣B∣ (X_s = (A,B)) | 18.7, 2.07; for r > 1.9·10⁸: 44, 103 |
| r > 12,441: ‖X_s(x,·)‖₂ | 1.7 |

(`xsum17.py` adds up the ranges of r. The L⁴ norm contains the part r > 2·10¹¹. An independent program, `xf17.py`, gives the same Gauss sums in 13 digits, and 87.8 for the largest value of |Xc| at the Gauss points.)

For the functionals `modes17.py` does the same, with the weights β of 916. It gives N₀ = 1.319, N₁ = 0.856, N₂ = 0.782 and N₃ = 0.0015, so **E ≤ 12.05** and **C_e ≤ 22.1**. (The functionals have small jumps, see 922 §1 (6).)

## 4. One quadratic form for all constants
Let q_j be nonnegative quadratic forms of v = Jz and t_j > 0. If

 M(z) = ‖z‖_+² + κ_S∫v·Sv − Σ_jq_j(Jz)/t_j ≥ 0 for all z,

then −∫v·Sv ≤ y²/κ_S and q_j(v) ≤ t_jy² for all j. The form M is a quadratic form in the same fields u as the form of condition (A), at every point. So the cells of 916 apply, and they are easier here: there are no functionals, and every pivot must be positive. `mform.py` contains the form, its change under the errors of the flow and the majorants, `cellm.py` runs the cells.

The q_j are weighted integrals of a², b², χ² and aχ over the cut-off functions of §6, and of |v_k|². On each cell the weights are replaced by polynomials that are larger (`w917.py`).

**The harmonics separately.** Coupling all harmonics is expensive and not necessary.

**Lemma 5 (the steady part alone).** Let A₂² and B₂² be the means over a period of |Ũ|² and |∇Ũ|² at a point, 0 < σ < 1, and q = σ/(δε(A₂²/(ην) + B₂²/C₀)), p = q/(1+q). Then

 ‖z‖_+² ≥ ην‖∇z_s‖² + δ∫(pε+ε₀)|∇(U₀·∇ψ_s)|² + (1−σ)(ην‖∇z̃‖² + C₀‖z̃‖²).

*Proof.* The steady part of φ_T is U₀·∇ψ_s + g with g = ⟨Ũ·∇Tψ̃⟩, and ∇^⊥g = ⟨Ũ·∇Tz̃ − Tz̃·∇Ũ⟩, so |∇g| ≤ A₂|∇z̃| + B₂|z̃| at every point, with the norms in time on the right. Hence |∇g|² ≤ (A₂²/(ην) + B₂²/C₀)(ην|∇z̃|² + C₀|z̃|²). Now |∇(φ_T)_s|² ≥ p|∇(U₀·∇ψ_s)|² − q|∇g|². ∎

The steady part of v is v^♯ − ∇^⊥(εg), where v^♯ = ∇^⊥(ψ_s − (ε+ε₀)U₀·∇ψ_s) belongs to z_s alone. And

 |∇^⊥(εg)|² ≤ G_g(ην|∇z̃|² + C₀|z̃|²), G_g = ε²A₂²/(ην) + (εB₂+ε′A₂)²/C₀.

So if the weights satisfy Σq_j(v^♯)/t_j ≤ (reserve of z_s) and γ is the largest value of G_g times the weights, then q_j(v_s) ≤ t_j(1 + γ/(1−σ))y².

**Lemma 6 (the harmonics |k| ≥ 6).** Let S_* be the largest value of |S| in time at a point, and s_j the sum of the norms of the harmonics l ≥ j of S as multiplication operators. Suppose h > 0 is continuous, with a gradient that jumps only downwards, and

 −ηνΔh + (c₆ − κ_S(1+γ_6²)(S_* + s_1 + s_2/3 + s_3/5 + s_4/10 + s_5/10 + s_6))h ≥ 0, c₆ = C₀ + 0.04γ_6·6Ω.

Then the harmonics |k| ≥ 6 of z may be left out in the strain term of M, if κ_S(Λ_ks_{6−k}) with Λ = 10, 10, 5, 3, 1 is added to the weight of |v_k|², k = 1,…,5, and κ_Ss_6 to that of |v_s|².

*Proof.* The operator T kills |k| ≥ 6 on both sides, so v_k = (1 − iγ_k sgn k)z_k there, and the harmonics |k| ≤ 5 of v depend only on those of z. The strain term is a sum of the part with low harmonics only, of −2∫v_L·S̃v_H and of the part with high harmonics, which is at most ∫S_*|v_H|². Harmonic k ≤ 5 meets the high ones only through the harmonics l ≥ 6−k of S, so |2∫v_k·S̃v_H| ≤ ∫s_{6−k}(Λ_k|v_k|² + |v_H|²/Λ_k).
It remains to show ην|∇g|² + (C₀+0.04γ_kkΩ)|g|² ≥ κ_S(1+γ_k²)w|g|² in the integral for scalar functions g with g = 0 on the wall, where w is the bracket. For k = 6 put g = hφ: ∫|∇g|² = ∫h²|∇φ|² + ∫∇h·∇(hφ²) ≥ −∫(Δh/h)g². For k > 6 the difference of the two sides grows by (0.04(γ_kk−6γ_6)Ω − κ_S(γ_k²−γ_6²)w)|g|² ≥ 0, since w ≤ 5. ∎

`barta6.py` finds h = min(h₁,H): h₁ is a cubic spline on r < 20 with −ηνΔh₁ + … > 0 checked by Bernstein coefficients on 48,000 cells, and H is a constant, which is enough where S_* is small.

**The groups.** The more weights are treated at the same time, the larger the t_j must be. So the weights of v_s are divided into four groups, each with its own σ and its own run of the cells. Together with the run for the harmonics 1 to 5 and the strain (κ_S = 0.028) these are five forms M, and all five are positive (`cellm.py`, elimination up to r = 9.57·10⁸, the lemmas of 909 §7 beyond).

| group | σ | quantity | t_j | factor (1 + γ/(1−σ))^{1/2} |
|---|---|---|---|---|
| near | 0.7 | ∫(η₁a)², ∫(η₁b)² | 1.4·10⁶, 10⁵ | 1.0446 |
| | | ∫∣∇η₁∣²∣v_s∣² , ∫A₂²∣v_s∣² , ∫M∣v_s∣² | 500, 750, 4.8·10⁷ | |
| box, a | 0.9 | t_1, t_3, t_8 | 800, 5.3, 2.3 | 1.0005 |
| box, b | 0.9 | t_2, t_4, t_5, t_6, t_7 | 4.9, 4.3, 0.135, 0.053, 9 | 1.0569 |
| far | 0.8 | t_9, t_10 | 24,700, 273 | 1.0004 |
| | | ∫(ηa)², ∫(ηb)² | 1.1·10⁷, 5.1·10⁵ | |
| | | ∫a²∣∇η∣², ∫b²∣∇η∣² | 22, 1.43 | |

(The factor belongs to t_j^{1/2}. The quantities are defined in §6 and §7. In the run of the cells M was a table with slightly rounded values. The final solutions exceed it by at most the factor 1.0752, so 5.17·10⁷ is used for the last number of the first group.)

**The flow far out.** For r > 2,600 the cells use the steady part of the flow. The tails of its harmonics 1 to 3 change M by at most 2·10⁻³ of the reserve (`osctail.py`, as in Lemma 9 of 916). The harmonics of z are then independent. For k ≥ 1 the form is positive at every point: there |S₀| ≤ 10⁻³ (`osc8.py`), and |v_k| ≤ 1.23|z_k| + ε|∇φ_k|, so κ_S|S₀||v_k|² is below C₀|z_k|² + δε|∇φ_k|².

In what follows the t_j, κ_S^{−1} and β_i are multiplied by 1.012, 1.012 and 1.004. This pays for a loss of 4·10⁻³ in the forms and in (A). Needed are the 2·10⁻³ above and at most 5·10⁻⁴ for the two versions of the flow (919 §8).


**The strain far out.** For large r one part of v·Sv does not become small compared with the reserve: 2S₁₂ψ_y∂_x(Eφ), where E = ε + ε₀. In M it carries a factor ϑ(r) that falls from 1 at r = R₂ to 0 at 100R₂. Here and in §6

 R₂ = 209,999.

Beyond R₂ the steady flow is the explicit formula of 914 §5. `maj17.py` bounds each of its derivatives for all r ≥ R₂ at once: in parabolic coordinates every derivative is a finite sum of terms s^{−a}ln^b(s)c(t), and each term is largest at the smallest s. Some of the results, for x > 0:

| | in the wake | potential part, in all directions |
|---|---|---|
| ∣u₁∣ | 1.987r^{−1/2} | 0.225r^{−1} |
| ‖u₁(x,·)‖₂ | 1.41x^{−1/4} | |
| ‖∂₁u₁(x,·)‖₂ | 0.611x^{−5/4} | ∣∂₁u₁∣ ≤ 0.226r^{−2} |
| ∣yS₁₂∣ | 0.731r^{−1/2} | 0.226r^{−1} |
| ‖y∂₁S₁₂(x,·)‖₂ | 0.506x^{−5/4} | ∣∂₁S₁₂∣ ≤ 0.452r^{−3} |

The stream function ψ_s of z_s enters through three quantities: N(x) = ‖∂_y²ψ_s(x,·)‖₂ with ‖N‖₂ ≤ (ην)^{−1/2}y, D(x) = ‖w₀^{1/2}∂_x∂_yψ_s(x,·)‖₂ with ∫_{|x|>250}D² ≤ 2y² (w₀ = δ(pε+ε₀), Lemma 14), and the mean of ∂_yψ_s over the wake.

**Lemma 7.** Let Y(x) = max(|x|,R₂)^{1/2} and m(x) = ψ_s(x,Y)/Y, which is the mean of ∂_yψ_s(x,·) over (0,Y). Then

 |∂_yψ_s(x,y) − m(x)| ≤ 2^{−1/2}max(|y|,Y)^{1/2}N(x),
 |m(x)| ≤ 2^{−1/2}{(∫_x^∞2dx′/(Yw₀))^{1/2} + (∫_x^∞dx′/(4Y³))^{1/2}(ην)^{−1/2}}y for x ≥ R₂.

At x = R₂ this is 1.82y. For 250 < |x| < R₂ one has |m| ≤ 4.2y, and for |x| < 250 |m| ≤ 8.9y.

*Proof.* ∂_yψ_s takes the value m(x) somewhere in (0,Y). This gives the first bound, by Cauchy–Schwarz on the half line. Next, m′ = ∂_xψ_s(x,Y)/Y + (Y′/Y)(∂_yψ_s(x,Y) − m), and |∂_xψ_s(x,Y)| ≤ Y^{1/2}(2w₀(x))^{−1/2}D(x) since ψ_s = 0 on the axis and w₀ increases with r. For fields of compact support m vanishes for large x, so the second bound follows by integration from ∞; it extends to all fields by density. For −R₂ < x < −250 integrate from −∞. On |x| < 250 use ‖∂_x∂_yψ_s‖₂ ≤ (2ην)^{−1/2}y without a weight. ∎

**Lemma 8 (the strain beyond R₂).** 2∫(1−ϑ)S₁₂ψ_y∂_x(Eφ) ≤ 0.2y².

*Proof.* Integrate by parts in x. The left side is −2∫Eφ{(1−ϑ)S₁₂ψ_xy + ((1−ϑ)∂₁S₁₂ − ∂₁ϑS₁₂)ψ_y}. On each half circle φ vanishes at both ends, so ∫φ²sin^{−2}θdθ ≤ 4∫φ_θ²dθ, that is ‖E^{1/2}φ/y‖₂ ≤ 2‖E^{1/2}∇φ‖₂ ≤ 2δ^{−1/2}y. So the first term is at most (4·2^{1/2}/δ)sup|yS₁₂|y² = 0.05y². In the second put |ψ_y| ≤ |m| + 2^{−1/2}max(|y|,Y)^{1/2}N. With the table this is at most 4δ^{−1/2}·0.014y². ∎

## 5. The abstract part
Lv = g with g = f − 2Σβ_i^{1/2}c_ie_i.

**The set of forces.** The fixed point is taken among forces f = f_w + ∂₁(He₁) with a steady function H that vanishes near the cylinder. f_w is bounded in the dual of W. H stands for the two parts of the quadratic term that are not known to be in L² far out: a², and the product 4aA with the steady part X_s = (A,B) of the explicit term for r > 12,441 (Lemma 17). For such an H the numbers

 sup_x‖H(x,·)‖_{L¹}, ‖∂_xH‖_{L²_xL¹_y}, ‖∂_yH‖_{L²_xL¹_y}, ‖|∂_y|^{1/2}H‖₂ and ‖H w₀^{−1/2}‖₂

are finite. For H = θa² they are at most μ²y², 2μGy, 2μGy, 2^{1/2}μGy and what is estimated in Lemma 15, if ‖a(x,·)‖₂ ≤ μy for all x and w₀ is the weight of the strong norm. For 4aA the same estimates hold with ‖A(x,·)‖₂ ≤ 1.7s and ‖∂_yA‖₂ ≤ 5s (`dya17.py`: a Gauss sum gives 4.4; these numbers are only used multiplied by ‖F(ū)‖). They add at most 15 per cent. Such forces form a convex set, closed under weak limits. The norm of ∂₁(He₁) in the dual of ‖·‖_+ is at most c‖Hw₀^{−1/2}‖₂ (Lemma 14), so Theorem D″ applies to all of them.

**Lemma 9.** Put X = ν‖∇v‖₂², V_W = (ηX + C₀j₂²y²)^{1/2}. Then
1. ‖ṽ‖₂ ≤ j₂y with j₂ = 32.3 (Lemma 16);
2. X ≤ y²/κ_S′ + V_W + 2sC_ey + 2.3μGS_b·F y, where F is the norm of f before scaling (at most 5.2·10⁻⁷), and S_b is the bound of (∫sup_y|b|²dx)^{1/2} per y;
3. sup_t‖ṽ(t)‖₂² ≤ j₂²y² + 2T{(u_mj₂y + t_{A}^{1/2}y)G + (1+2Es)V_W}, u_m ≥ |U − e₁|, and t_A the bound for ∫A₂²|v_s|²;
4. ‖ṽ‖₄⁴ ≤ 0.17093 sup_t‖ṽ(t)‖₂²·G².

*Proof.* 2. is the energy identity ν‖∇v‖² = −∫v·Sv + g(v) (912, §4). Its last term comes from H: ⟨∂₁(He₁),v⟩ = −∫H∂₁a = ∫H∂₂b = −∫∂₂H b, which is at most ‖∂_yH‖_{L²L¹}(∫sup_y|b|²dx)^{1/2}. (With the numbers of §8 it is below 1.2y, about two per cent of the sum.)
3. The equation of ṽ is paired with ṽ over [s,t], and averaged over s (908, Lemma V). The tensor is the oscillating part of u⊗v + v⊗u, u = U − e₁, which is u⊗ṽ + ṽ⊗u + Ũ⊗v_s + v_s⊗Ũ up to a steady part. By the remark after Lemma 1 it is at most (‖|u||ṽ|‖₂ + ‖A₂|v_s|‖₂)‖∇ṽ‖₂. H is steady and does not act on ṽ. 4. is the Gagliardo–Nirenberg inequality. ∎

## 6. The steady part beyond a box
As in 912 let ζ = 1 − A(x)B(y) with the box p, q = 100, 300 and s, t = 20, 200, and V = ∇^⊥(ζχ). By Lemma 2 of 912 V solves the Oseen system in the plane with a force (f₁,f₂) and a tensor.

**Lemma 10.** Write dζ = (∫sup_y|∇ζ|²dx)^{1/2}, ddζ = (∫sup_y(y|∇²ζ|)²dx)^{1/2} with |∇²ζ| = |ζ_xx| + 2|ζ_xy| + |ζ_yy|, C_H for the Hardy constant of 912 §3 on (s,t), and t_1,…,t_7 for the bounds of the following integrals per y²:

 t_1: ∫|A′|(Ba + B′χ)², t_2: ∫(3|A′|B|b| + |A″|B|χ|)², t_3: ∫4AB′²b², t_4: ∫Ay²B″²b², t_5: ∫y²A″²B²b²,
 t_6: ∫|u₀|²(|∇ζ|² + 2y²|∇²ζ|²)|v_s|², t_7: ∫2Kζ²(u₂a + u₁b)²

(u₀ = (u₁,u₂) = U₀ − e₁; K = K(r) is 1 for r < R₂ and 0 for r > 3R₂). Then ‖f_1‖_{1,2} and ‖f_2‖_{1,2} are at most y times

 F₁ = (2t_1)^{1/2} + (p+q)^{1/2}(t_3^{1/2} + C_Ht_4^{1/2}) + 2(2(q−p)t_5)^{1/2} + 4(qt_6)^{1/2} + T_g(2dζ+2ddζ) + 2o_Fj₂ + 2νG(dζ+ddζ) + F_α,
 F₂ = (2(q−p)t_2)^{1/2} + 2(2qt_6)^{1/2} + 2T_gdζ + 2o_Fj₂ + 2νGdζ + F_β,

where T_g = (ην)^{1/2}(1+2Es)/y, o_F = (∫sup_y(A₂(|∇ζ| + 2^{1/2}y|∇²ζ|))²dx)^{1/2}, and F_α ≤ 1.26, F_β ≤ 0.06, T_β ≤ 1.5 are the numbers of Lemma 11, which come from the wake beyond R₂. The tensors other than T₁₁ have together at most the L² norm

 T₀ = t_7^{1/2} + T_β + (2t_8)^{1/2} + T_g + 2^{1/2}j₂ sup(ζA₂), t_8: ∫ν²(χΔζ + 2∇ζ·∇χ)².

*Proof.* The formulas for the forces are those of 912, Lemma 2. ∫|A′|dx = 2, ∫A dx = p + q, and A″, B are supported in |x| < q, so Cauchy–Schwarz in x gives the first terms; for the integrals over (y,∞) Hardy's inequality is used with C_H if the integrand lives in (s,t), and with 2 otherwise. The stress is −(u₀⊗v_s + v_s⊗u₀) − ⟨ũ⊗ṽ + ṽ⊗ũ⟩ + T_g. Multiplied with the derivatives of ζ it gives forces: 𝒯∇ζ, 𝒯^T∇^⊥ζ and ∫_y^∞𝒯:∇∇^⊥ζ. The trace is a pressure. A symmetric trace-free tensor satisfies |𝒯e| = 2^{−1/2}|𝒯||e|. T_g exists by Riesz's theorem with ‖T_g‖₂ ≤ (ην)^{1/2}‖g‖. The viscous forces are −2νΔχ∇ζ·∇σ − νσΔχΔζ in the test field σ. ∎

**The wake term beyond R₂.** The tensor 2ζ(u₁a − u₂b)e₁⊗e₁ is not in L², but only just. The part with the factor K is in L², and its norm is one of the t_j.

**Lemma 11.** (i) The part with 1−K is the sum of a tensor Te₁⊗e₁ with ‖T‖₂ ≤ T_αy, T_α = 2, and of the divergence of a tensor that equals the force Fe₁ with ‖F‖_{1,2} ≤ 1.05y. Moreover ‖∂_yT‖₂ ≤ 0.05(G + 9.2y).
(ii) The same part of the off-diagonal component, (1−K)(u₂a + u₁b)(e₁⊗e₂ + e₂⊗e₁), is the sum of a tensor with norm at most 1.5y and of forces with ‖F₁‖_{1,2} ≤ 0.21y and ‖F₂‖_{1,2} ≤ 0.06y.

*Proof.* Write a = ψ_y − ∂_y(Eφ) and b = −ψ_x + ∂_x(Eφ) (ψ = ψ_s; the oscillating flow vanishes there).
*The tensor* is −2(1−K)(u₁∂_y(Eφ) + u₂b). Since ∫φ²dθ ≤ ∫φ_θ²dθ on half circles, ‖u₁∂_y(Eφ)‖₂ ≤ (1+κ)sup(|u₁|E^{1/2})δ^{−1/2}y with κ = sup rE′/E = 0.83. Here |u₁|E^{1/2} ~ r^{−0.1}. The terms with u₂ are smaller by a factor r^{−1/2}; for ψ_x = (φ − u₂ψ_y)/(1+u₁) use Hardy's inequality.
*The force* is 2∂₁((1−K)u₁ψ_y) = 2(1−K)u₁ψ_xy + hψ_y, h = 2∂₁((1−K)u₁). The first term is at most ∫sup_y|2u₁w₀^{−1/2}|D dx ≤ 0.26y. In the second use Lemma 7:

 ‖hψ_y‖_{1,2} ≤ ∫‖h(x,·)‖₂|m(x)|dx + 2^{−1/2}(∫‖max(|y|,Y)^{1/2}h(x,·)‖₂²dx)^{1/2}‖N‖₂,

and the table gives 0.62 + 0.07 for the wake and 0.10 for the potential part.
*The derivative of T.* ∂_y²(Eφ) = ψ_yy − ∂_ya, so its main part is at most 2sup|u₁|((ην)^{−1/2}y + G) with sup|u₁| ≤ 0.0044 for r > R₂. In the other parts a derivative falls on u₁, u₂ or K, and they are smaller by a factor r^{−1/2}.
(ii) The largest part of the tensor is u₁∂_x(Eφ), estimated like u₁∂_y(Eφ). In u₁ψ_x one uses ψ_x = (φ − u₂ψ_y)/(1+u₁) again. The product u₂ψ_y is treated as a force, like u₁ψ_y; it is smaller by the factor r^{−1/2}. (`maj17.py` contains all these estimates: `farwake`, `farwake12`.) ∎

**Lemma 12.** Let t_9 bound ∫4K(ζ(u₁a−u₂b))² and t_10 ∫4ζ²(∂_yu₁)²a² (K = 1 for r < R₂, 0 for r > 3R₂), T₁₁ = t_9^{1/2} + T_α, T₁₁′ = 2(sup ζ(|u₁|+|u₂|) + sup ζ|u₂|)G/y + t_10^{1/2} + 2t_6^{1/2} + 0.1(G/y + 9.2), and Λ = ½(T₁₁T₁₁′)^{1/2}. Then for every x

 ‖V₁(x,·)‖₂ ≤ μy, μ = F₁ + ½F₂ + (2ν)^{−1/2}T₀ + Λ; ‖V₂(x,·)‖₂ ≤ μ_by, μ_b = ½(F₁+F₂) + (2ν)^{−1/2}T₀ + Λ;
 (∫θ sup_y|V₂|²dx)^{1/2} ≤ S_by, S_b = ρ(F₁+F₂) + (2ν)^{−1/2}T₀ + Λ, θ = 1 − η⁴.

*Proof.* Lemma 1 of 912, with ‖T₁₁‖₂ ≤ T₁₁y and ‖∂_yT₁₁‖₂ ≤ T₁₁′y. In T₁₁′ the first three terms belong to ζ∂_ya and ζ∂_yb, to a∂_yu₁ and to ∂_yζ. The last one contains ∂_yT of Lemma 11 and the term 2ζb∂_yu₂; this one is small, since ζ|∂_yu₂| ≤ 3.5·10⁻⁴ (`dyu2.py`). (For the sections of V₂ and a general tensor: |V̂₂| ≤ |ξ₁||T̂|/|iξ₁ + ν|ξ|²| ≤ |T̂|/(1+ν²ξ₁²)^{1/2}, and ∫dξ₁/(1+ν²ξ₁²) = π/ν, so the constant is the same as for V₁.) ρ comes from part 4 of that lemma: `reach` in `close18.py`.
The part H of the force adds at most 0.9μGF to the first two and 7μGF to the last one: with |ξ_i||Ĥ| ≤ p_i(ξ₁), ‖p_i‖₂ ≤ (2π)^{1/2}·2.3μGF, the multiplier −iξ₁²ξ₂/(|ξ|²(iξ₁+ν|ξ|²)) gives ∫|V̂₂|dξ₂ ≤ ∫min(|ξ₂|p₁,|ξ₁|p₂)|ξ|^{−2}dξ₂ ≤ p₁ + 2p₂. These numbers are below 0.03. The constants F_α and T_β are rounded up by more than that. ∎

## 7. The products
η = η(r) is 1 for r < 1,400 and 0 for r > 4,200, η₁ is 1 for r < 250 and 0 for r > 330. The bounds of ‖ηa‖₂, ‖ηb‖₂, ‖a∇η‖₂, ‖b∇η‖₂ and the same for η₁v_s belong to the t_j. So ‖ηa‖₄² ≤ 0.17093^{1/2}‖ηa‖₂(G + ‖a∇η‖₂).

**Lemma 13 (v_s⊗v_s without its largest part).** Split 1 = η₁⁴ + (η⁴−η₁⁴) + (1−η⁴). The first part of v_s⊗v_s is a tensor with bound (4ην)^{−1/2}‖η₁v_s‖₄². In the other two the term a²∂₁σ₁ is left out; what remains has the bounds (ην)^{−1/2}(‖ηa‖₄‖ηb‖₄ + ½‖ηb‖₄²) and (ην)^{−1/2}(μ + ½μ_b)S_by². The squares of the three numbers add.

*Proof.* −(a²−b²)∂₁σ₁ − ab(∂₂σ₁+∂₁σ₂) without a²∂₁σ₁ is at most |b|(b²+4a²)^{1/2}·½|∇σ| ≤ (|ab| + ½b²)|∇σ|, because |∇σ|² ≥ 4(∂₁σ₁)² + (∂₂σ₁+∂₁σ₂)² after integration. Beyond r = 1,400 ‖a b‖₂ ≤ sup_x‖a(x,·)‖₂(∫sup_y|b|²dx)^{1/2}. The last sentence is Lemma 1. ∎

**Lemma 14 (∂_x∂_yψ for the steady part of a field z).** Let w₀ = δ(pε + ε₀) with p from Lemma 5 for σ = 0.05, and φ = U₀·∇ψ_s. Then

 ∫_{r>250}w₀(∂_x∂_yψ_s)² ≤ 1.6{0.03ην‖∇z_s‖₂² + ∫w₀|∇φ|²}.

*Proof.* Far out ∂_x∂_yψ is nearly ∂_yφ, so the constant would be 1. The difference of the two sides is a quadratic form in the jets of ψ_s, and the cells of §4 show that it is positive (run `xy`; the largest value in a spline space is 1.18 instead of 1.6). For r > 9.57·10⁸ see `tail17.py`. ∎

**Lemma 15 (the term a²).** The term −∫(1−η₁⁴)a²∂₁σ₁ is at most Q(0.03ην‖∇σ_s‖² + ∫w₀|∇φ_σ|²)^{1/2} with

 Q² = 1.6∫(1−η₁⁴)a⁴/w₀ ≤ 1.6{‖ηa‖₄⁴/w₀(250) + μ³y³G(∫_{r>1400}w₀^{−2}dx)^{1/2}}.

*Proof.* ∂₁σ₁ = ∂_x∂_yψ_σ, and 1−η₁⁴ vanishes for r < 250. Use Lemma 14 and Cauchy–Schwarz. The weight w₀ grows with r. Split 1 = η⁴ + (1−η⁴). For the second part, on a vertical line ∫a⁴dy ≤ sup|a|²∫a² ≤ ‖a‖³‖∂_ya‖ ≤ μ³y³‖∂_ya(x,·)‖₂; divide by w₀ ≥ w₀(|x|) and use Cauchy–Schwarz in x. The integral converges because w₀ ~ r^{0.8}. ∎

**The mixed products.** ‖|v_s||ṽ|‖₂² ≤ ‖ηv_s‖₄²‖ṽ‖₄² + (μ²+S_b²)y²·j₂yG, because sup_y|ṽ|² ≤ ‖ṽ(x,·)‖₂‖∂_yṽ(x,·)‖₂ on each line, and the same with x for b. ‖|Xc||v|‖₂ ≤ s(X_t + X_s)y with
 X_s² the bound for ∫_{r<12,441}M|v_s|², M = max_{|c|=1}sup_t|Xc|², and X_t from Lemma 16.

**Lemma 16.** ∫M|ṽ|² ≤ X_t²y² with X_t = 32.3 sup M^{1/2}, and j₂ ≤ 32.3.

*Proof.* As Lemma 6 of 912, with one improvement. For k ≠ 0, ṽ_k = (1 − iγ_k sgn k)z_k − τ_k∇^⊥(εφ)_k. The reserve of z_k is C₀ + 0.04γ_kkΩ, not only C₀. Since γ_k = 0 for k ≤ 2, the quotient (1+γ_k²)/(C₀ + 0.04γ_kkΩ) is at most 1/C₀ = 500. The second part contributes δ^{−1}(4.25^{1/2} + 69^{1/2})² = 538, with the constant 69 in the Hardy inequality ∫ε′²φ² ≤ 69∫ε|∂_rφ|² (`hardy17.c`: a solution of the Riccati inequality on 1 < r < 121, where ε′ ≠ 0). Both are parts of ‖z‖_+², so the squares add: 1,038 < 32.3². ∎

**Lemma 17 (products with the explicit part for r > ρ = 12,441).** Let X_s = (A,B) be the steady part of Xc and |c| ≤ s. For r > ρ let r^{1/2}|X_s| ≤ C_As, r|B| ≤ C_Bs, and let N_As be a bound of the L² norm of X_s on the part r > ρ of each vertical line. Then the terms with v_s and X_s in r > ρ are at most

 4·1.6^{1/2}C_Aμsy{2/w₀(ρ) + 2∫_ρ^∞dx/(xw₀(x))}^{1/2} in the norm of Lemma 14, and 2(ην)^{−1/2}sy{2(μ+μ_b)C_Bρ^{−1/2} + S_bN_A} in the viscous norm.

*Proof.* 2(v_s⊗X_s + X_s⊗v_s):∇σ = 4(aA − bB)∂₁σ₁ + 2(aB + bA)(∂₂σ₁ + ∂₁σ₂). The term with aA is paired with ∂₁σ₁ in the strong norm, as in Lemma 15: ∫a²A²/w₀ ≤ ∫sup_y(A²/w₀)‖a(x,·)‖₂²dx, and r ≥ max(|x|,ρ). For the others Cauchy–Schwarz on each vertical line gives ‖aB‖₂ ≤ μyC_Bs(∫max(|x|,ρ)^{−2}dx)^{1/2} = 2μyC_Bsρ^{−1/2}, the same for bB, and ‖bA‖₂ ≤ S_bN_Asy. ∎

These are small: 2,330 and 1,150 of 676,000. (The constants for r > 1.9·10⁸ are larger, but there the weights are.) The oscillating part of v and all parts of X with r < ρ are contained in X_t and X_s above.

**The frequency term with v.** 2δ(c)⟨v,∂_τσ⟩ = −2δ(c)⟨∂_τṽ,σ̃⟩, and the equation of ṽ gives the bound 2D|c|Ω̄^{−1}{1 + 2Es + (ην)^{−1/2}(νG + ‖ṽ‖₂ + ‖|u||ṽ|‖₂ + ‖A₂|v_s|‖₂)}, |δ(c)| ≤ D|c|.

## 8. The result
The constants are R ≤ 0.1371 (915), the t_j of §4 with their factors, those of §3, and the sections of Lemma 12 (at y = 0.87: μy = 247, μ_by = 166, S_by = 98). `close18.py` puts them together:

 b(1−R)² = max_{0≤y≤1}(0.95)^{−1/2}[(V² + a_*² + d²)^{1/2} + d_v],

where V collects the terms that are paired with (ην)^{1/2}‖∇σ‖, a_* the terms of Lemmas 15 and 17 that are paired with the norm of Lemma 14, d the frequency term of Xc and d_v that of v. (Lemma 14 uses 5 per cent of the reserve of the oscillating part. This gives the factor 0.95.) The largest value is taken near y = 0.87, and there

| part | size |
|---|---|
| Xc⊗Xc | 1.08·10⁵ |
| Xc⊗v | 5.7·10⁴ |
| ṽ⊗ṽ | 2.0·10⁴ |
| v_s⊗v_s and v_s⊗ṽ | 4.43·10⁵ |
| frequency change times ∂_τXc | 3.5·10⁴ |
| frequency change times ∂_τv | 1.3·10⁴ |
| products with Xc for r > 12,441 | 3.5·10³ |

All quantities are nondecreasing in y and in s = (y(1−y))^{1/2}. So on each of 500 intervals of y the value at the right end, with the largest s of the interval, is an upper bound. The result is

 **b ≤ 9.13·10⁵, so ‖F(ū)‖ ≤ 2.74·10⁻⁷ is enough.**

The flow of 914 has ‖F(ū)‖ ≤ 2.04·10⁻⁷. Hence 4b‖F(ū)‖ ≤ 0.745 < 1.

(A first version had 8.97·10⁵ and 0.732. The program had multiplied the t_j by the numbers in the last column of the table in §4 instead of their squares, and two small factors were missing: 920 §6.)

*How sensitive is this?* Without the error of the solutions x_i (R = 0) the allowed value would be 3.7·10⁻⁷, for R = 0.25 it is 2.0·10⁻⁷. The largest contribution comes from the steady part of v, whose constants are the crudest ones.

## 9. What is missing
1. An independent check. The lemmas and the programs have been checked by their author only.
2. The formula of §8 is evaluated in double precision, without bounds for the rounding. It has about 60 operations with positive numbers. The integrals in it are one-dimensional; with four times as many points they change by 10⁻⁷ of their value. The margin is 25 per cent.
