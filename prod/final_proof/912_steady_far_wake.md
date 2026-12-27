# 912 — The steady part in the far wake, and a cleaner orbit

**Status.** Lemmas 1–3 and the energy identity are proved by hand. The constants in §6 are floating point.
**The last open constant of the closing inequality is now settled: with it the inequality allows ‖F(ū)‖ ≤ 1.1·10⁻⁶.** §9 describes the recomputed orbit. §10 lists what is missing.

## 1. What is needed
The approximate inverse of the linearised equation has an abstract part v = Jz₀ with ‖z₀‖_+ ≤ y (908 §3). Its square div(v⊗v) must be small in the dual of the test norm. For the oscillating part of v this is Lemma V of 908. For the steady part

  v₀ = (a, b) = ∇^⊥χ = (χ_y, −χ_x),  χ odd in y,

nothing controls ‖v₀‖₂ at infinity, and 911 had to leave its constant g₄ open.

Known from the reserve ‖z₀‖_+ (z_s = ∇^⊥ψ the steady part of z₀, φ = U₀·∇ψ, U₀ = e₁ + u the mean flow):

  ην‖∇z_s‖₂² + δ∫ε̂|∇φ|² ≤ y²,  ε̂ ≈ κr^{0.8},  χ = ψ − ε̂φ (far out).  (1)

On a bounded region every integral of a quadratic expression in v₀ is at most a computable constant times y² (`const912.py`). The question is only what happens at infinity.

**Why the old argument stops.** In 908 the multiplier grew like r and the wake terms u₁a were in L². With r^{0.8} they miss L² by a factor r^{0.1}.

**The way out.** Read x as time. A force that is integrable in x with values in L²(dy) changes a(x,·) in L²(dy) by at most its norm. In this class the wake terms are harmless, and so is the cut around the cylinder.

## 2. Oseen flow driven by such forces
Write ‖f‖_{1,2} = ∫‖f(x,·)‖_{L²(dy)}dx.

**Lemma 1.** Let T ∈ L²(ℝ²), ‖f‖_{1,2} < ∞, and let V solve −νΔV + ∂₁V + ∇P = f + div T in the plane. Split V₂ = V₂ᵀ + V₂^f. Then

1. ‖V₁(x,·)‖₂ ≤ ‖f₁‖_{1,2} + ½‖f₂‖_{1,2} + (2ν)^{-1/2}‖T‖₂ for every x, and this tends to 0 as |x| → ∞.
   If only T₁₁ ≠ 0, the last term may be replaced by ½(‖T₁₁‖₂‖∂_yT₁₁‖₂)^{1/2}.
2. ‖V₂^f(x,·)‖₂ ≤ ½(‖f₁‖_{1,2} + ‖f₂‖_{1,2}).
3. ∫sup_y|V₂ᵀ|²dx ≤ ‖T‖₂²/2ν, and ≤ ¼‖T₁₁‖₂‖∂_yT₁₁‖₂ if only T₁₁ ≠ 0.
4. Let f = 0 outside |x| ≤ q, |y| ≤ t. Then sup_y|V₂^f(x,y)| ≤ (2t)^{1/2}(‖f₁‖_{1,2} + ‖f₂‖_{1,2})/(πd) for |x| ≥ q + d.
   Outside the wake |V₂^f| is at most half of this, with d the distance to the box, up to an exponentially small error.

*Proof.* Take the Fourier transform in y only (dual variable ξ₂, h = |ξ₂|) and put Δ = (1 + 4ν²h²)^{1/2}, s₊ = (Δ − 1)/2ν, s₋ = (Δ + 1)/2ν. So νs₊² + s₊ = νh², and s₊ ≤ h ≤ s₋. The residues at ξ₁ = ±ih, is₊, −is₋ give V̂_i(x) = Σ_j∫k_ij(x − x′,ξ₂)f̂_j(x′,ξ₂)dx′ with

| | x > 0 | x < 0 |
|---|---|---|
| k₁₁ | (Δ+1)/(2Δ)·e^{−s₊x} − ½e^{−hx} | ½e^{−h∣x∣} − (Δ−1)/(2Δ)·e^{−s₋∣x∣} |
| k₁₂ = k₂₁ | i sgn ξ₂·[½e^{−hx} − (νh/Δ)e^{−s₊x}] | i sgn ξ₂·[½e^{−h∣x∣} − (νh/Δ)e^{−s₋∣x∣}] |
| k₂₂ | ½e^{−hx} − (Δ−1)/(2Δ)·e^{−s₊x} | (Δ+1)/(2Δ)·e^{−s₋∣x∣} − ½e^{−h∣x∣} |

(checked against the integrals to nine digits). Each entry is a difference of two nonnegative numbers. Since s₊ ≤ h ≤ s₋ and νh/Δ ≤ ½, this gives |k₁₁| ≤ 1 and |k₁₂|, |k₂₂| ≤ ½. Minkowski's inequality in x′ gives the f-terms in 1 and 2. They tend to 0 as |x| → ∞ by dominated convergence, because k_ij(d,ξ₂) → 0 as |d| → ∞ for each ξ₂ ≠ 0.

For T use both variables. |V̂₁| ≤ |ξ₂||T̂|/|iξ₁ + ν|ξ|²| and |V̂₂| ≤ |ξ₁||T̂|/|iξ₁ + ν|ξ|²| (908, Lemma O). The first bound and ∫ξ₂²dξ₁/(ξ₁² + ν²|ξ|⁴) ≤ π/ν give the T-term in 1; it tends to 0 because this holds for T of compact support, and these are dense. The second gives ‖V₂ᵀ‖₂ ≤ ‖T‖₂ and ‖∂_yV₂ᵀ‖₂ ≤ ‖T‖₂/2ν, since |ξ₁ξ₂| ≤ |ξ|²/2. Now use sup|g|² ≤ ‖g‖₂‖g′‖₂ on each line.
If only T₁₁ ≠ 0, then V̂₁ and V̂₂ have the multipliers iξ₁ξ₂²/(|ξ|²(iξ₁ + ν|ξ|²)) and −iξ₁²ξ₂/(|ξ|²(iξ₁ + ν|ξ|²)). The first is at most ξ₂²/|ξ|², and ∫ξ₂⁴/|ξ|⁴dξ₁ = π|ξ₂|/2, so ‖V₁(x,·)‖₂² ≤ ¼‖|∂_y|^{1/2}T₁₁‖₂². The second is at most |ξ₁ξ₂|/|ξ|² ≤ ½.

For 4: |f̂(x′,ξ₂)| ≤ (2t)^{1/2}‖f(x′,·)‖₂ and (2π)^{-1}∫|k₂j(d,ξ₂)|dξ₂ ≤ 1/(πd). Indeed ∫½e^{−hd}dξ₂ = 1/d, and with dh = Δds₊/(2νh) also ∫(νh/Δ)e^{−s₊d}dξ₂ = 1/d and ∫((Δ−1)/2Δ)e^{−s₊d}dξ₂ = ∫(s₊/h)e^{−s₊d}ds₊ ≤ 1/d. Upstream the second terms carry e^{−d/ν}.
Outside the wake use the fundamental solution E₂₁ = −y/(2πr²) − ν∂_yΦ, E₂₂ = x/(2πr²) + ν∂_xΦ with Φ = (2πν)^{-1}e^{x/2ν}K₀(r/2ν), and ‖f‖_{L¹} ≤ (2t)^{1/2}‖f‖_{1,2}. ∎

## 3. Cutting out a box
Let ζ = 1 − A(x)B(y), where A = 1 for |x| < p, A = 0 for |x| > q, B = 1 for |y| < s, B = 0 for |y| > t. Put

  V = ∇^⊥(ζχ), extended by 0 to the whole plane.

So V = v₀ outside the box |x| < q, |y| < t.

**Lemma 2.** V solves the Oseen system in the plane with a force f + div T. The linear transport term contributes

 f₁ = −A′∂_y(Bχ) + 2AB′b + ∫_y^∞(AB″ + A″B)b dy′ (for y > 0, even in y),  f₂ = −3A′Bb + A″Bχ.

The viscous term, the wake terms with u, the products with the oscillating part and the steady force g₀ = div T_g of v₀ add

- the tensors ν(χΔζ + 2∇ζ·∇χ)(e₂⊗e₁ − e₁⊗e₂), ζ(u⊗v₀ + v₀⊗u), ζ·mean(ũ⊗ṽ + ṽ⊗ũ) and ζT_g;
- forces supported in the box, each with a factor ν, u or T_g and a derivative of ζ.

*Proof.* Test with s = ∇^⊥σ, σ ∈ C_c^∞ odd in y, and compare with the equation of v₀ tested with s′ = ∇^⊥(ζσ), which is admissible. For the transport term

 ∫∂₁V·s − ∫∂₁v₀·s′ = ∫(χ∇ζ_x + ζ_x∇χ + 2χ_x∇ζ)·∇σ + ∫χ_xΔζ σ.

Insert ∇σ = (−s₂,s₁), χ_x = −b, χ_y = a. In the last integral σ(x,y) = ∫₀^y s₁dy′; exchanging the order of integration turns it into a force on s₁. This gives
 f₁ = ζ_xa + ζ_xyχ − 2ζ_yb − ∫_y^∞bΔζ dy′ and f₂ = 3ζ_xb − ζ_xxχ,
which is the formula above, because Ba + B′χ = ∂_y(Bχ). The other terms follow in the same way from ∂_js′_i = ζ∂_js_i + ∂_jζ s_i + ∂_jσ(∇^⊥ζ)_i + σ∂_j(∇^⊥ζ)_i and ∫∇V:∇s = ∫Δ(ζχ)Δσ. ∎

The point of the first formula is the sum Ba + B′χ. Estimated one by one its two terms are twice as large.

**Bounds.** All of these are linear in v₀ and local, except for the integrals over (y,∞). For these, ‖∫_y^∞g‖₂ ≤ C‖yg‖₂ with C = 2 (Hardy), and C = 1.28 if g lives in s < |y| < t = 10s (an eigenvalue problem on a line). By Cauchy–Schwarz ‖f‖_{1,2} ≤ (∫dx/w)^{1/2}(∫∫w|f|²)^{1/2}, and the last factor is a quadratic-form constant.

## 4. Nothing else is hidden at infinity
**Lemma 3.** The field V is the solution of Lemma 1 for the force of Lemma 2, provided the wake term 2ζu₁a is treated as in §5.

*Proof.* The difference D of the two is a tempered divergence-free solution of −νΔD + ∂₁D + ∇P = 0. Its Fourier transform is supported at ξ = 0, so D is a polynomial. By (1) and the anisotropic Hardy inequality (909, Lemma 4) ∫ρ^{−1.2}|V|² < ∞ with ρ² = x² + |y|^{10/3}. So ∫|V|² = O(R^{1.2}) on the box |x| < R, |y| < R^{0.6}. The solution of Lemma 1 has bounded sections or is in L², so its integral over this box is O(R). A polynomial D ≠ 0 would give at least cR^{1.6}. ∎

**Consequence: the energy identity.** By Lemma 1 the sections of V tend to 0 in the mean as |x| → ∞. So the equation may be tested with ∇^⊥(Z_Rχ), Z_R a cut-off at |x|, |y| ~ R, and all terms with a derivative of Z_R tend to 0. The largest are bounded by R^{-1}∫_{|x|<2R}‖v₀(x,·)‖₂²dx, because |χ|² ≤ |y|‖a(x,·)‖₂². This gives

  ν‖∇v‖₂² = −∫v·Sv + g(v), steady part included,  (2)

which 911 used without proof.

## 5. The wake term far out
On bounded regions the tensor 2ζu₁a is in L², and its constant there is computed. For x > R₂ = 10⁴ write a = ψ_y − (ε̂φ)_y and ψ_y = α(x) + (ψ_y − α), where α(x) is the mean of ψ_y(x,·) for the Gauss measure with variance νx.

- *The part with φ.* |u₁| ≤ 2x^{−1/2}, so ‖2u₁(ε̂φ)_y‖₂ ≤ 4κ^{1/2}δ^{−1/2}R₂^{−0.1}y ≤ 1.6y.
- *The part with ψ_y − α.* In the wake u₁² ≤ (3.92 + o(1))x^{−1}e^{−y²/2νx}. The Gauss–Poincaré inequality has the constant νx, so the factors x cancel: ‖2u₁(ψ_y − α)‖₂² ≤ 4·3.92ν‖ψ_yy‖₂² ≤ (7.3y)². Outside the wake u₁ ≈ 0.224x/r², and a Hardy inequality on each line gives less than 2.5y.
- *The mean α* gives a force, ∂₁(2u₁α) = 2α∂₁u₁ + 2u₁α′. By Cauchy–Schwarz for the Gauss measure

  ∫w|α′|²dx ≤ (1 + o(1))y²,  w = δε̂(x)(2πνx)^{1/2} ~ x^{1.3}.

  Since ∫^∞dx/w < ∞, α has a limit, which must be 0 by (1), and |α(x)| ≤ (∫_x^∞dx′/w)^{1/2}y ~ x^{−0.15}. With ‖∂₁u₁(x,·)‖₂ ≤ 0.61x^{−5/4} and ‖u₁(x,·)‖₂ ≤ 1.40x^{−1/4} the force is in L¹_xL²_y, with norm at most 3y.

## 6. The constants
Box p, q = 100, 300 and s, t = 20, 200. Largest values per unit y (`const912.py`, harmonics ≤ 2 coupled, r < 10⁶; without the oscillating harmonics they agree to 0.2 %):

| quantity | bound |
|---|---|
| −A′∂_y(Bχ) in L¹_xL²_y | 20 |
| 2AB′b and ∫_y^∞AB″b | 22 and 23 |
| ∫_y^∞A″Bb | 5 |
| f₂ | 16 |
| forces with u in the box | 3 |
| ‖2ζ(u₁a − u₂b)‖₂ up to R₂, and with ∂_yu₁ instead of u₁ | 37 and 2.7 |
| ‖ζ(u⊗v₀)₁₂‖ and the viscous tensor | 0.7 and 0.4 |
| ‖a‖₂, ‖b‖₂ on r < 170 | 287, 67 |
| ‖ηa‖₂, ‖ηb‖₂, η = 1 for r < 700, 0 for r > 2,100 | 1,025, 258 |

One more constant is new. The force g in (2) contains the functionals, and 911 estimated them by E|c|‖v‖_Z. It is better to bound them on Jz₀ directly (`func912.py`):

  Σc_iβ_i^{1/2}e_i(Jz₀) ≤ **4.6**|c|y.

This lowers the bound on ‖∇v‖₂ from 26 to 15 at the critical y = 0.64.

**Result for v₀ beyond r = 700, per unit y:** ‖a(x,·)‖₂ ≤ 114 on every line, and (∫sup_y|b|²dx)^{1/2} ≤ 49.

**The square of v₀.** Let s be a test field, T = v₀⊗v₀.
- *ab.* Near the box ‖η²ab‖₂ ≤ ‖ηa‖₄‖ηb‖₄ with ‖g‖₄² ≤ 0.414‖g‖₂‖∇g‖₂. Far out ‖(1−η²)ab‖₂ ≤ 114·49y². It is paired with ‖∇s‖₂.
- *a² − b²* is paired with ∂₁s₁ only. For r > 170 the test norm of 911 controls this with the large weight δε̂. Far out ∫a⁴/(δε̂) ≤ (sup_x‖a(x,·)‖₂)³‖∂_ya‖₂(∫(δε̂)^{−2}dx)^{1/2}, and this integral converges because 2·0.8 > 1.

At y = 1 the dual norm of div(v₀⊗v₀) is at most 7.8·10⁴, and that of the products of v₀ with the oscillating part 3.4·10⁴.

## 7. The closing inequality with all constants
`far912.py`, for ‖f‖ = 1:

| part at the maximum y = 0.64 | |
|---|---|
| explicit part squared (b_XX = 1.49·10⁵) | 1.37·10⁵ |
| explicit × abstract | 9·10³ |
| v₀⊗v₀ | 4.3·10⁴ |
| v₀ × oscillating part | 2.0·10⁴ |
| oscillating part squared | 2·10³ |
| **b** (with R = 0.033) | **2.26·10⁵** |
| **allowed ‖F(ū)‖ = 1/4b** | **1.1·10⁻⁶** |

In the table of 911 this corresponds to g₄ ≈ 135.

## 8. Two remarks on the structure
**Only a self-map is needed.** The equation is f = −F(ū) − N(Gf,Gf) for the force f. By compactness the right side is weakly continuous on bounded sets of the dual space, so Tychonoff's theorem gives a solution as soon as the ball of radius 2‖F(ū)‖ is mapped into itself. The bound b is needed for N(w,w) only, not for its polarised form.

**The weaker norm.** Identity (2) pairs the force with v itself. There the force is needed in the dual of the weaker norm ην‖∇z‖² + C₀‖z̃‖² (911 §6), and far out a² is not in that space. But it is a force ∂₁(He₁) with H = (1−η²)a² ∈ L³ up to an L² tensor (908, Lemma P), and 908 §6, step 1, removes such a force by an explicit field. Its size is ‖H‖₃ ≤ ‖a‖₆² ≤ 0.74·114^{4/3}·16^{2/3}y² ≤ 2,700y² (Sz.-Nagy on each line), and this enters with the factor ‖f‖ ≈ 2·10⁻⁶. So it changes the constants by less than one per cent.

## 9. The orbit from scratch
(in progress)

## 10. What is missing
(to be written)
