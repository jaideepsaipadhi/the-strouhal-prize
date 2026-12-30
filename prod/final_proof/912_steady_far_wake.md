# 912 — The steady part in the far wake, and a cleaner orbit

**Status.** Lemmas 1–6 and the energy identity are proved by hand. All numbers are floating point.
**The last open constant of the closing inequality is settled: it allows ‖F(ū)‖ ≤ 1.1·10⁻⁶. The recomputed orbit has about 5·10⁻⁸ on test spaces, and at most 2.2·10⁻⁷ by an estimate from above (r < 2,200).** This is not yet a proof. §11 lists what is missing.

> **Later (30 Dec, see 917).** Lemmas 1–3 and the energy identity (2) are used in the final proof. The numbers of §§5–7 are not: they were computed on test spaces, and 917 replaces them by upper bounds. With those the inequality allows 2.36·10⁻⁷ instead of 1.1·10⁻⁶.
>
> **Later (28 Dec, see 913 and 914).** The residual now has a guaranteed bound: ‖F(ū)‖ ≤ 2.04·10⁻⁷ on the whole exterior, for an orbit that was improved once more (17 harmonics, a better explicit part). Lemma 5 below, whose constant is not known on a graded mesh, is no longer needed. In the table of §9 the entry for the harmonics 15–20 is only a lower bound from a coarse test space; by my estimate the true value was nearer 10⁻⁸. The certificates are computed again in 915, and the two small terms of §11 are bounded there.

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
The old orbit was a sum of an interior solution, an exterior solution and nine corrections on different meshes (911 §2). It is now computed again (`orb9.py`).

**Form.** Every harmonic is *one* spline of degree 9 in ln r and an angular variable x, plus explicit functions:
- near the cylinder the stream (r − 2 + 1/r) sin θ, far out the wake of 910, with an analytic blend at r ≈ 600;
- far out a potential flow for each of the harmonics 1, 2 and 3 (see below).

The map x ↦ θ stretches the wake: θ = C(r) sinh(bx)/b with C = 2.8r^{−1/2}(1 + r/100)^{−1/2}. There are 64 or 72 angular intervals.

| harmonics | radial step near the wall, for 10 < r < 60, r < 150, r < 450 | ends at r = |
|---|---|---|
| 0, 1, 2 | 0.063, 0.55, 0.75, 1.1 | 3·10⁶, 2,200, 850–900 |
| 3, 4, 5 | 0.063, 0.40, 0.50, 0.75 | 560, 400, 290 |
| 6, 7, 8 | 0.063, 0.38, 0.45, 0.45 | 240, 200, 165 |
| 9–11 and 12–14 | 0.063–0.072, 0.36–0.40, 0.45 | 130–90 |

Each group is solved by Newton's method with the others fixed; the largest system has 472,000 unknowns. After two rounds the discrete equations hold to 10⁻¹⁰.

**A mistake on the way: the ends.** The first version looked perfect, 5·10⁻⁸ near the cylinder and 1.2·10⁻⁷ for r < 1,000. But harmonic 1 had been set to zero at r = 2,200. With test fields that *pass* r = 2,200 the residual is 1.9·10⁻⁵, 17 times more than allowed. The reason is simple.

**Lemma 4 (the price of an end).** Let harmonic k of the flow be a dipole for r < R, ψ = 2Re(A cos θ r^{−1}e^{ikτ}), and zero beyond. For test fields of harmonic k let the test norm satisfy ‖z‖_Z² ≤ c²‖z‖₂² + ην‖∇z‖². Then the residual has at least the dual norm

 (1 + O(R^{−1})) √π kΩ|A|/(cR).

*Proof.* The dipole is a gradient, u = ∇φ, so ∂_τu + ∂₁u − νΔu = ∇(∂_τφ + ∂₁φ). Hence the pairing with z is the boundary term ∮_{r=R}(∂_τφ + ∂₁φ)z·n. Here φ = 2Re(A sin θ r^{−1}e^{ikτ}). Take z = ∇Φ with Φ = r sin θ inside and −R²r^{−1}sin θ outside, times the phase of ∂_τφ. Its normal component is continuous, the time average of ‖z‖₂² is πR², and that of the pairing is πkΩ|A|. The kink at r = R is smoothed on a unit scale, and ∂₁φ is smaller than ∂_τφ by a factor of order 1/R. ∎

An oscillating force on the cylinder always leaves such a dipole. Here |A| = 0.0101 for k = 1. In the norm of 911, c² = C₀ + δεΩ² = 0.127. A no-slip end doubles the pressure jump, so the lemma predicts 2·1.9·0.0101/2,200 = 1.8·10⁻⁵. This is what is measured.

*The old checks could not see this*, because all their test fields for the harmonics k ≥ 1 ended at r = 1,200 or before.

**The remedy.** Put the potential part into the explicit part: for k = 1, 2, 3

 ψ_k = B(r) Σ_{n≤N_k} c_{kn}r^{−n}·(cos nθ for odd k, sin nθ for even k),  N_k = 5, 3, 2, B a smooth switch.

The c_{kn} are unknowns of the Newton step. They are fixed by the requirement that the spline part vanishes outside the wake near its end. There it is now below 5·10⁻¹². In the same way all five constants of the explicit wake are unknowns, fixed by the steady spline part at 3,000 < r < 10⁵: p₀ = −0.7025745446, c₂ = −33.899, d₂ = −3.2861, c₄ = −358.8, d₄ = −89.1. The steady spline part then falls like r^{−2.5}, as it should if the next constants (c₆, d₆) are missing. It is 3·10⁻⁸ at r ~ 2·10⁴. So **for r > 10⁴ the whole flow is an explicit formula**, up to about 10⁻⁷ in the stream function.

**The residual on test spaces.** The test meshes are finer than the mesh of the orbit and pass all its ends. This matters: on a test mesh with the same step the residual of harmonic 9 came out 80 times smaller than the estimate below, on the finer mesh 3 times.

| test fields | old orbit | new orbit |
|---|---|---|
| r < 130, harmonics 0–14, step 0.22 | 2.0·10⁻⁷ (r < 110) | **4.8·10⁻⁸** |
| r < 60, harmonics 15–20 | | 2·10⁻⁹ |
| r < 10⁶, steady, step 0.35 at first | 2.9·10⁻⁷ | 1.8·10⁻⁸ |
| 100 < r < 3·10⁴, harmonic 1 | | 1.5·10⁻⁸ |
| 300 < r < 2·10⁴, harmonics 2 and 3 | | 2·10⁻⁹ |

Together **‖F(ū)‖ ≈ 5·10⁻⁸ on the whole exterior**, 22 times less than the 1.1·10⁻⁶ allowed in §7.

**An estimate from the other side.** A test space only gives a lower bound for a dual norm. Here is an upper one.

**Lemma 5.** Let ρ_k be harmonic k of the residual ∂_τω + u·∇ω − νΔω, and let F vanish on a spline space S. If every ψ ∈ H² has an approximation Πψ ∈ S with

 ‖ψ − Πψ‖_{L²(T)} ≤ C(h₁²‖∂₁²ψ‖ + h₂²‖∂₂²ψ‖) on every cell T with sides h₁, h₂,

then ‖F‖_{Z′}² ≤ C²(ην)^{-1}Σ_kΣ_T(h₁⁴ + h₂⁴)‖ρ_k‖²_{L²(T)}, up to the overlap of the regions on the right.

*Proof.* F(∇^⊥ψ) = ∫ρψ = ∫ρ(ψ − Πψ). Use Cauchy–Schwarz twice and ‖∂₁²ψ‖² + ‖∂₂²ψ‖² ≤ ‖∇z‖² for z = ∇^⊥ψ. ∎

For splines of maximal smoothness C = π⁻² if h₁, h₂ are the *largest* steps of the mesh (Sande, Manni and Speleers, arXiv:1810.13418, Theorem 1 and Corollary 1). Here the steps grow slowly with r, and the lemma needs the local step. The constant is then a little larger; it is the norm of an explicit operator on a line and has yet to be computed. With C = π⁻² and local steps (`est9.py`; in long cells and for k ≥ 1 the bound ‖ψ − Πψ‖ ≤ (h/π)‖∇ψ‖ is used if it is better; ρ is computed at 10 × 10 points per cell from the equation itself, so this is also an independent check of the solver):

| harmonics | 0 | 1 | 2 | 3–5 | 6–8 | 9–11 | 12–14 | all |
|---|---|---|---|---|---|---|---|---|
| r < 2,200 | 1.1·10⁻⁷ | 1.3·10⁻⁷ | 1.0·10⁻⁷ | 8·10⁻⁸ | 4·10⁻⁸ | 1.4·10⁻⁸ | 1.2·10⁻⁸ | **2.2·10⁻⁷** |

This is four times the value on the test spaces, and that is to be expected: the error of a spline oscillates with the period h, not 2h. It is still five times below what is allowed. For r > 2,200 the cells are too long for this estimate. There the residual of the explicit formula has to be bounded directly, as in 910 §3.

## 10. How exact do the other constants have to be?
Not very. Multiply *all* constants of the closing inequality (b_XX, R, 1,664, μ, j₂, m, E, C_e and those of §6) by the same factor f:

| f | 1 | 1.25 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|
| allowed ‖F(ū)‖ | 1.1·10⁻⁶ | 8.0·10⁻⁷ | 6.2·10⁻⁷ | 4.0·10⁻⁷ | 2.7·10⁻⁷ | 1.9·10⁻⁷ |

So even with every constant wrong by a factor 2.5 at the same time, the inequality closes with the *upper* estimate 2.2·10⁻⁷. This helps with the rigorous part: crude bounds are enough. Some can then be proved by hand. An example:

**Lemma 6.** ‖(Jz)~‖₂ ≤ 36‖z‖_+ (computed: 16.2).

*Proof.* For k ≠ 0, (Jz)_k = (1 − iγ_k sgn k)z_k − τ_k∇^⊥(εφ)_k with φ = D_t(Tψ). The first part is at most (1 + 0.7²)^{1/2}C₀^{−1/2} = 27.3 times (C₀‖z̃‖²)^{1/2}. For the second, ‖ε𝓛z_T‖₂² ≤ 4.25∫ε|𝓛z_T|². And φ = 0 on the wall, so on each ray ∫ε′²φ²r dr ≤ K∫ε(∂_rφ)²r dr with a one-dimensional Hardy constant, K = 68.5 for the ε of 909. Both together are at most δ^{−1/2}(4.25^{1/2} + K^{1/2}) = 23.1 times (δ∫ε|𝓛z_T|²)^{1/2}. The two square roots are parts of ‖z‖_+, so the sum is at most (27.3² + 23.1²)^{1/2}‖z‖_+. ∎

With 36 instead of 16.2 the allowed error is 1.06·10⁻⁶ instead of 1.11·10⁻⁶.

## 11. What is missing
1. **The certificates have the same defect at their ends.** Their dipole is 4.2 per unit |c|, and harmonic 1 ends at r ≈ 650 and again at 1,750. By Lemma 4 this adds about 0.015 to R = 0.033. That is harmless here (the table in §10 uses R = 0.045), but the test fields of 911 ended at r = 900 and did not show it. The certificates should be computed once more in the form of §9: one spline per harmonic, explicit tails and explicit wake.
2. **The weaker norm.** Identity (2) needs the force in the weaker dual norm. The estimate of Lemma 5 is already in that norm. For b_XX the ratio (assumed: 2) has to be computed.
3. **Two small terms**: δ∂_τṽ (about 2 % of b), and the products of the certificates with v₀ beyond r = 3·10⁴.
4. **Rounding.** Enclosures for (A), for the orbit, for the certificates, for b_XX and for the constants. With one polynomial per cell for every harmonic and the margin above this is now a finite and fairly crude computation. The orbit comes first: Lemma 5 with a proved C on the graded mesh, exact integrals of polynomials for ρ, and an explicit formula beyond r = 3,000.
5. **An independent check** of the lemmas and the code.

## Files
`scripts/a909/`: `const912.py` (constants of §6), `resmaps.py`, `func912.py` (C_e), `far912.py` (§7; output of the constants in `const912_final.log`), `sens912.py` (§10).
`scripts/a908/`: `orb9.py` and `scat.c` (the orbit), `res9.py` (residual on test spaces), `est9.py` (Lemma 5), `run912/` (meshes and run scripts), `osg2.py` (map, option `RCMAP`), `wakeorb.py` (blend).
The orbit itself (`orbit912b_*.npz`, 40 MB) is kept with the session's output files.
