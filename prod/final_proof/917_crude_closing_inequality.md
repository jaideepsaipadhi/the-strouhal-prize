# 917 — The closing inequality with crude constants

**Status.** Lemmas 1–3 are proved by hand. The numbers in §3 are floating point. @@STATUS@@

## 1. Why
The closing inequality of 912 has about 25 constants. All of them are floating-point numbers so far. The largest term was b_XX = 1.49·10⁵, the dual norm of the quadratic term on the explicit part of the solution. It had two weak points:
- it was computed on a test space, so it is only a lower bound;
- it was computed in the strong norm, while the energy identity needs the weak one (912 §11.2). The ratio of the two was a guess.

Both points disappear if the quadratic term is estimated by hand. This costs a factor of 2.5 in this term. The guaranteed bound ‖F(ū)‖ ≤ 2.04·10⁻⁷ of 914 leaves enough room for that.

Notation as in 912: w = v + Σβ_i^{1/2}c_i′x_i, v = Jz₀, ‖z₀‖_+ ≤ y, |c′|² ≤ 4y(1−y), and the frequency change is δ = Σβ_i^{1/2}c_i′d_i. The quadratic term is N(w,δ)(z) = −⟨w⊗w,∇z⟩ − δ⟨w,∂_τz⟩. The weak norm is ‖z‖_W² = ην‖∇z‖² + C₀‖z̃‖² ≤ ‖z‖_+².

## 2. The explicit part by hand
Write Xc = Σβ_i^{1/2}c_ix_i and δ(c) = Σβ_i^{1/2}c_id_i.

**Lemma 1.** For every c, the dual norm of N(Xc,δ(c)) in W is at most

 (4ην)^{−1/2}‖Xc‖₄² + C₀^{−1/2}|δ(c)|·‖∂_τXc‖₂.

*Proof.* The first part is Lemma N of 908: ∇z is trace-free and only its symmetric part counts, so |⟨w⊗w,∇z⟩| ≤ ½‖|w|²‖₂‖∇z‖₂. In the second part ∂_τXc has no steady harmonic, so |⟨∂_τXc,z⟩| ≤ ‖∂_τXc‖₂‖z̃‖₂. ∎

**Lemma 2 (all directions at once).** Let C be an orthogonal 35 × 35 matrix, y_a = Σ_iC_aiβ_i^{1/2}x_i, and A_1 = ‖y_1‖₄, A_2 = ‖y_2‖₄, A_3 = ‖(Σ_{a≥3}|y_a|²)^{1/2}‖₄. Then ‖Xc‖₄² ≤ (A_1² + A_2² + A_3²)|c|².

*Proof.* Xc = Σ(Cc)_ay_a. Use the triangle inequality and Cauchy–Schwarz, first in the sum over a ≥ 3 at each point, then in the three parts. ∎

Two directions dominate: the L² norms of the y_a are 1,278, 309, 23, 14, … The first one is the slowly decaying amplitude of the vortex street. Its frequency change is 6.42, all others together have 0.2.

**Lemma 3 (explicit times abstract part).** In r < ρ the mixed term 2(Xc′)⊗v is at most 2(4ην)^{−1/2}‖Xc′‖₄‖v‖_{L⁴(r<ρ)}. Beyond ρ the oscillating part of v is estimated in the same way, and the steady part by Lemma 3 of 915.

So everything about the explicit part is now an integral of explicit functions, plus the residual R of 915.

## 3. Does it still close?
Yes. `close17.py` puts the parts together as `far912.py` did. All constants of the abstract part are multiplied by one factor f. (For ‖ṽ‖₂ ≤ j₂y the value j₂ = 36 of 912, Lemma 6, is used, which is proved by hand.)

@@TABLE@@

So it is enough to know every constant of the abstract part up to a factor @@FMAX@@.

## 4. What has to be shown for the abstract part
These are the constants, with the computed values (911 §5, 912 §6). They are the largest ratios of quadratic forms of z₀ to ‖z₀‖_+².

| | quantity | computed |
|---|---|---|
| 1 | −∫v·Sv, v = Jz₀, all harmonics | 6.65 |
| 2 | the oscillating part of (ū−e₁)⊗v + v⊗(ū−e₁), squared | 120 |
| 3 | Σc_iβ_i^{1/2}e_i in the dual norm, squared | 47 |
| 4 | Σc_iβ_i^{1/2}e_i(Jz₀), squared | 21 |
| 5 | the steady part v₀ on r < 170 and r < 2,100, squared | 8·10⁴, 10⁶ |
| 6 | the forces and tensors that appear when a box is cut out (912 §3) | 11 numbers |

Since squares may be too large by a factor of 6, several of these can be proved at the same time: it is enough to show that one quadratic form,

 ‖z‖_+² − Σ_jq_j(z)/t_j,

is nonnegative, with t_j six times the computed value or more. This is the same kind of problem as condition (A), and the cells of 916 apply. It is easier, because no functionals are needed and the margins are large. No cell needs a sharp bound.

**A change of the reserve.** Constant 1 is not small for high harmonics if only C₀‖z_k‖² is available: a harmonic k ≥ 6 is not seen by the terms with ε. So condition (A) is proved in 916 with a slightly stronger norm: C₀ is replaced by C₀ + 0.04γ_kkΩ. This costs nothing visible, because the form contains γ_kkΩ‖z_k‖² itself.
