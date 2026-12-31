# 922 — The last lemmas once more: what had to be repaired

**Status.** All lemmas that the proof uses have been derived again: those of 917, and those of 908, 909, 912, 913, 914, 915 and 916 on which they rest. (The backward error bounds for the elimination in 916 §4 are standard and were only read again.) Seven places in 917 and 909 were wrong or incomplete. All of them could be repaired, and the constants hardly change. In the other documents some hypotheses and small arguments were missing (§2). One estimate could be improved. **The new bound is b ≤ 8.77·10⁵, so 4b‖F(ū)‖ ≤ 0.716 < 1** (before: 9.13·10⁵ and 0.745).
The complete proof is now written as a paper, `paper/strouhal.tex`. This document only says what changed and why.

> **Note (30 December).** The paper has been written again since then, with full proofs in Sections 10 to 14. The numbers of sections, lemmas and tables that are mentioned below belong to the first version. 923 says what was added. One factor in Lemma 10 of 917 (the force F₁) is corrected there; b does not change.

## 1. What was wrong in 917 and 909

**(1) The far part of a² (Lemma 9.2 and §5).** The square a² of the steady part is not in L² far out. It is carried along as a force ∂₁(He₁) with H = θa². There θ = 1 − η₁⁴, which starts at r = 250. But this is inside the box of §6, and there the bound ‖a(x,·)‖₂ ≤ μy is not known. The derivative of θ had been ignored too.
*Repair.* H = (1−η⁴)a² (and 4aA for r > 12,441 with a smooth switch) starts at r = 1,400. The part between 250 and 1,400 stays in the other force f_w. Then f_w is no longer bounded by ‖f‖ in the weaker norm, but only by (1 + (b_w − b)φ)‖f‖ ≤ 1.02‖f‖, where b_w ≤ 9.31·10⁵ is the constant of the quadratic term without H in the weaker norm and φ ≤ 2.67·10⁻⁷ the radius of the ball.

**(2) The part of H in S_b (Lemma 12).** The argument gave sup_y∫|V₂|²dx where ∫sup_y|V₂|²dx is needed. The two are not the same, and with the norms of H that were used there the second one can be infinite (it fails by a logarithm).
*Repair.* Other norms of H, see Lemma 2 below.

**(3) Forces beyond R₂ (Lemma 12).** The number ρ (`reach`) is valid for forces in the box only. It had also been applied to the forces F_α and F_β of Lemma 11, which live in r > 210,000.
*Repair.* A separate estimate, Lemma 3 below. It gives 1.4y instead of 0.24y. (S_b is about 110y.)

**(4) ρ itself.** For points in the wake the cut-off was taken at r = |x| instead of r = (x² + y²)^{1/2}. With the right value for the cone |y| < x/4 the number changes from 0.1853 to 0.1856. (`elementary.py` later gave the sharper bound 0.1840. The proof uses 0.186.)

**(5) One term in `maj17.py`** (`farwake12`, the product u₁u₂ψ_y) had a factor 1/R too much. It is estimated again with the anisotropic Hardy inequality (909, Lemma 4). T_β is 1.7 instead of 1.5.

**(6) Jumps of the functionals (Lemma 4, and 915).** The functions L_i = νχω(m_i) are not continuous. Their harmonics 3 to 5 end at r = 719.9 with a tiny jump, and their even harmonics are not exactly zero on the axis y = 0, although they are odd in y. The integration by parts for e_i(Jz₀) in Lemma 4 ignored this. With a jump e_i(Jz₀) is not even bounded by ‖z₀‖_+ alone.
*Repair.* The jumps are subtracted. For |c| ≤ 1 their norm in L² is 7.6·10⁻⁴ on the axis and 4.5·10⁻⁸ on the circle. So the bound of e_i(Jz₀) gets an additional term 3·10⁻⁴‖∇Jz₀‖₂, which is harmless in the energy inequality. The strong form of e_i in 915 has the terms on the axis, but not those on the circle. They add at most 1.1·10⁻⁵ to R: R ≤ 0.1372 instead of 0.1371. (Found by `check_explicit.py`, which computes the norms of the functionals and of the explicit part with the second program.)

**(7) Jumps of the vorticity of ū (909, Lemma 1).** The same happens with the flow. The even harmonics of its vorticity do not vanish exactly on the axis, because splines do not know the condition of symmetry. The values are below 1.2·10⁻⁷. The formula for the form of (A) needs Δφ, φ = D_tTψ, and Δφ contains ∇ω(ū). A jump of ω(ū) gives a term on the axis, ∫ε[ω]∂_xψ_TΔψ_T, that no part of ‖z‖_+ controls. So with such a flow (A) is strictly speaking false, however small the jump is.
*Repair.* The multiplier J is our choice. In φ we take a flow ū^♯ with a Lipschitz continuous vorticity, which differs from ū only in strips of width 0.005 along the axis (and along the circles where the pieces of ū are joined). L* and F contain ū itself. Lemma 4 below bounds what this changes: at most 2.7·10⁻⁴‖z‖_+². With the 2.5·10⁻³ of 919 §8 the loss is now 3·10⁻³. The constants t_j, κ_S^{−1} and β_i had been multiplied with factors for a loss of 4·10⁻³ from the beginning, so none of them changes.

Smaller things: the derivative of T₁₁ is bounded more carefully (it was too large before); 2ζ|∂_yu₂||b| for r > 12,441 had no bound (`dyu2.py` has been run up to r = 228,800: |∂_yu₂| ≤ 1.63r^{−3/2}); in t₆ the number |∇²ζ| is the Euclidean norm of the matrix.

## 2. What was missing
- *Compactness.* The fixed point argument (912 §8) needs strong convergence in L² on bounded sets, also in time. It follows from the term 0.04γ_kkΩ‖z_k‖² in the reserve: it makes the high harmonics small, uniformly. This term is in the programs (916, 917), but it was not in the definition of ‖z‖_+ in 908, 909 and 916. It belongs there.
- *Regularity of v = Jz₀.* Theorem D″ gives v in L² only, and the equation holds in the very weak sense. That ∇v is locally in L² and that v vanishes on the wall follows harmonic by harmonic, because the Stokes operator is self-adjoint. The sum over the harmonics again uses the term above.
- *Lemma K of 909* needs K ≥ 5 + L (the operator T vanishes on the harmonics above 5). This holds in all runs.
- *Lemma 6 of 909*: S = y₁ on the left half (see 920 §5).
- *The energy identity* needs that the sections of v tend to 0 as |x| → ∞, for all parts of the force. This holds for the part H as well. The cut-off function must be a fourth power, so that its derivatives can be absorbed, and the term from the time derivative needs the sum over the harmonics again.
- *The pointwise bound for the forces of the box* (paper, Lemma 5.1 (iv)) holds for |x| ≥ q + 1 and not for all |x| > q. It is used for |x| ≥ 1,358 only.

## 3. The new lemmas
**Lemma 1.** Let V be Oseen flow in the plane driven by div T with T₁₁ = T₂₂ = 0, T₁₂ = T₂₁ = t. Then ∫sup_y|V₂|²dx ≤ ‖t‖₂‖∂_yt‖₂.

*Proof.* The multiplier of V₂ is iξ₁(ξ₁² − ξ₂²)/(|ξ|²(iξ₁ + ν|ξ|²)), at most 1. Use sup|g|² ≤ ‖g‖₂‖g′‖₂ on each line. ∎

**Lemma 2.** Let H ∈ L³, ∇H ∈ L^{3/2}, and let V be driven by ∂₁(He₁). Then sup_x‖V_i(x,·)‖₂ and (∫sup_y|V₂|²dx)^{1/2} are at most 3(‖H‖₃‖∇H‖_{3/2})^{1/2} + 0.7(2ν)^{−1/2}‖∇H‖_{3/2}.

*Proof.* Let 𝒮 be the average over discs of radius 1. By Lemma P of 908 ‖H − 𝒮H‖₂ ≤ 0.65‖∇H‖_{3/2} and ‖∇𝒮H‖₂ ≤ 0.83‖∇H‖_{3/2}. The Leray projection V¹ of 𝒮H e₁ satisfies ∂₁V¹ + ∇p = ∂₁(𝒮H e₁). So V − V¹ is driven by a tensor in L² with norm at most 0.7‖∇H‖_{3/2}, and Lemma 1 of 912 applies to it. The components of V¹ are products of two Riesz transforms of 𝒮H. Each Riesz transform has the norm √3 on L³ and on L^{3/2}. Finally ∫sup_y|g|²dx ≤ ‖g‖₃‖∂_yg‖_{3/2}, because |g|² ≤ ∫|g∂_yg|dy on each line. ∎

For H = (1−η⁴)a² both norms are finite: ‖a‖₆³ ≤ μ²G for r > 1,400. The contribution to μ, μ_b and S_b is below 0.031.

**Lemma 3.** For the part 𝒯″ of the wake tensor beyond R₂ that is treated as a force in Lemma 11 of 917 (with ψ_y), (∫sup_y|V₂|²dx)^{1/2} ≤ 1.4y.

*Proof.* Three parts. The potential part of u: |u| ≤ 0.225/r and ‖ψ_y/r‖₂ ≤ 67y (909, Lemma 4). So the tensor is in L² with norm 30y, and its y-derivative is 4·10⁻⁴y. This gives 0.11y. The wake part with ψ_y − m (Lemma 7 of 917): norm 18.2y, derivative 0.18y, together 0.90y. The wake part with the mean m(x): here |V̂₂| ≤ min(|ξ₁Ĥ|/|ξ₂|, ½|Ĥ|), and the integral over ξ₂ of the norms in x is 0.30y. It converges at ξ₂ = 0 because m decays like x^{−0.15}, and at ∞ because the wake is smooth. ∎ (`farwake22.py`)

**Lemma 4 (the flow in the multiplier).** Let w(r,τ) be the value of ω(ū) on the axis from above, δ = min(0.005, r − 1), and let the stream function of ū^♯ − ū be ½wδ²f(s/δ) with f(t) = t²(1−t)³, s the arc from the axis, continued as an odd function of y. (δ goes to 0 at the wall, so that ū^♯ = 0 there. Then ∇ω(ū^♯) grows like 10⁻¹⁰/(r−1), but ∇ψ_T/(r−1) is in L² by Hardy's inequality, so φ is still in H².) If ū is replaced by ū^♯ in φ, then ⟨L*z,Jz⟩ − ‖z‖_+² differs from the integral over the cells by at most 2.7·10⁻⁴‖z‖_+².

*Proof.* Put u′ = ū^♯ − ū and χ = u′·∇ψ_T. Then |u′| ≤ 0.07δ|w|, |∇u′| ≤ 1.01|w|, |∂_sω(u′)| ≤ 9.1|w|/δ. The following terms arise.
1. L* contains ū and not ū^♯: ⟨u′·∇z − (∇u′)ᵀz, T∇^⊥(εφ)⟩.
2. ε∇^⊥φ·(∇^⊥φ + W∇ψ_T): the change is ε{2∇φ·∇χ − |∇χ|² + ω(u′)∇^⊥φ·∇ψ_T + W∇^⊥χ·∇ψ_T}. In the product of two steady factors only the even harmonics of W count, and they are O(δ) in the strip.
3. The viscous term: νε|Δψ_T|(|∂_sω(u′)||∂_rψ_T| + |∂_rω(u′)||∂_sψ_T|) and smaller ones.
4. The commutator, and the change of the norm.

In terms with φ∇ε one integrates by parts in s once more, since ∫f″ = 0; they are O(δ).
The norms in the strip: ‖Mz̃‖² ≤ 2δ sup M²‖z̃‖‖∂_yz̃‖; for z₀, with ρ = r(1+ln r), ‖Mz₀‖² ≤ 2δ{2 sup(M²ρ) + 8 sup(M²ρ²/r)}‖∇z₀‖² (sup|g|² ≤ ‖g‖‖g′‖ on each vertical line for g = z₀/ρ, and Hardy's inequality); and ∂_xψ₀ is zero on the axis, so its norm in the strip is at most 2^{−1/2}δ‖∇z₀‖. `axis22.py` computes w and adds up all terms: 1.4·10⁻⁵, 4.5·10⁻⁵, 1.4·10⁻⁴ and 6·10⁻⁵, together with the π-side and the steady multiplier 2.7·10⁻⁴. The jumps on the circles are below 10⁻¹⁸ and do not matter. ∎

The forms of 917 §4 contain φ and ∇φ only, so there are no terms on the axis, and their change is smaller.

**The gain.** In the product ab for r < 4,200 the two gradients had both been replaced by G. But ‖∇a‖‖∇b‖ ≤ ½G². This lowers the term "mid" from 2.25·10⁵ to 1.75·10⁵.

## 4. The new evaluation
`last.py` was written from the statements in the paper and not from `close18.py`. All constants are rounded up, so that the last inequality can be repeated from the tables of the paper alone.

| part (at the maximum, y = 0.862) | 917 | now |
|---|---|---|
| Xc⊗Xc | 1.08·10⁵ | 1.14·10⁵ |
| Xc⊗v, with the part r > 12,441 | 5.8·10⁴ | 5.8·10⁴ |
| v_s⊗v_s near, middle, far | 1.14, 2.25, 2.93·10⁵ | 1.13, 1.75, 2.85·10⁵ |
| a² | 1.49·10⁵ | 1.45·10⁵ |
| v_s⊗ṽ | 1.60·10⁵ | 1.59·10⁵ |
| frequency | 3.5·10⁴ and 1.3·10⁴ | 3.7·10⁴ and 1.3·10⁴ |
| **b** | **9.13·10⁵** | **8.77·10⁵** |

The program also checks that the set of forces is mapped into itself: the four conditions of §9 of the paper hold with 0.995, 0.81, 0.81 and 0.80 of what is allowed.

## 5. Checks
- `last_arb.py`: the last inequality once more, in ball arithmetic, typed from the text of the paper and in its notation. It confirms b ≤ 8.77·10⁵, 4b‖F(ū)‖ ≤ 0.716 and that the set of forces is mapped into itself. So the last formula is no longer a floating-point evaluation without error bounds.
- `sec6_arb.py`: every number in section 6 of the paper (the wake beyond R₂), in ball arithmetic from the constants printed there. Some numbers in the text had been rounded the wrong way, for example 0.31 instead of 0.32. They are corrected. The results of the section stay the same.
- `elementary.py`: the numbers d_ζ, d′_ζ, C_H, ϱ₁ and I₀ of the paper with explicit remainders. The true values of the first two are smaller than what the proof uses (0.302 and 0.623 instead of 0.310 and 0.967).
- `axis22.py`: Lemma 4.
- `check_explicit.py`: the bounds for the explicit part and the norms of the functionals (917 §3), with the second program (919). The largest values found are 87.0 for |Xc| (bound 90.1), 17.5 for r^{1/2}|X_s| (18.7), 2.05 for r|B| (2.07), 4.4 for ‖∇X_s‖ (5) and 1.23 for the sections (1.7). The norms of the functionals agree in four digits.
- `check_flowbounds.py`: the bounds of the flow outside the box and beyond R₂ (917 §6 and Lemma 11), by sampling with the second program for the flow (919). No larger value was found. The constants beyond R₂ are attained up to one per cent.
- `test_oseen.py`: Lemma 1 of 912 and Lemmas 1 and 2 above for 60 random tensors, forces and functions H, with the kernels of the plane in x. All ratios (left side)/(right side) are below 1; the largest is 0.84.
- `test_box.py`: the formulas for the forces and tensors that arise when the box is cut out (912, Lemma 2; 917, Lemma 10), for random smooth fields. Both sides agree to between 10⁻⁷ and 10⁻⁴, the accuracy of the quadrature.
- The constants beyond R₂ come from the majorants of `maj17.py`, combined in a new program. The old numbers for T_α, F_α, F_β and m are reproduced.

## 6. What is still open
Nothing in the chain of the proof that I know of. But all lemmas and all programs, also the second ones, were made with the same AI system. Before anyone relies on it, another person should read the paper and run or rewrite the programs.

## Files
`scripts/a922/`: `last.py` and `last_arb.py` (last inequality), `farwake22.py` and `sec6_arb.py` (the wake beyond R₂), `elementary.py`, `check_flowbounds.py`, `check_explicit.py`, `axis22.py`, `test_oseen.py`, `test_box.py`, `run/` (output). `paper/`: `strouhal.tex`, `sections/`, `strouhal.pdf`.
