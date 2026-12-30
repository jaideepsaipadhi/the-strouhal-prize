# 920 — A second program for the five forms behind the constant b

**Status.** The constant b of 917 rests on five quadratic forms M that must be positive for all fields. They had been computed by one program only. Now a second program, which shares no code with the first, has computed all five, and also the form of Lemma 14. **All six are positive**, and most of them with much room (§3).

Two mistakes were found on the way. Both are corrected, and the last inequality still holds.
- *In the evaluation of b* (`T917b.py`) a factor was used where its square belongs, and one factor was forgotten. **b ≤ 9.13·10⁵ replaces 8.97·10⁵, and 4b‖F(ū)‖ ≤ 0.745 replaces 0.732** (§6).
- *In the last step of the first program* two constants for the region r > 9.6·10⁸ were wrong. With the right ones the step was repeated, and the forms are still positive (§5).

The second program uses ordinary floating point without error bounds. It is a check, not a replacement.

## 1. The question
For a field z let y² = ‖z‖_+² be the reserve and v = Jz. 917 §4 collects weighted squares q_j(v) and the strain term in five groups and needs, for all z,

 M(z) = ‖z‖_+² + κ_S∫v·Sv − Σ_jq_j(Jz)/t_j ≥ 0.

Then −∫v·Sv ≤ y²/κ_S and q_j(v) ≤ t_jy², and these numbers enter b. Four of the groups concern the steady part of v (near, box a, box b, far). The fifth, V, contains the harmonics up to 5 and the strain with κ_S = 0.028. Lemma 14 of 917 needs a sixth form,

 1.6{0.03ην‖∇z_s‖² + ∫w₀|∇φ|²} − ∫_{r>250}w₀(∂_x∂_yψ_s)² ≥ 0.

Write M = N − Q with the reserve N. The number

 λ = sup Q/N

says more than the sign of M: M is positive exactly if λ < 1, and 1 − λ is the room. (For Lemma 14 put N = {…}, and λ must be below 1.6.)

## 2. The second program
Everything is written from the text of 917 §§4, 6 and 7. The flow comes from `flow2.py` of 919, which computes only values of the stream functions.

| part | first program | second program |
|---|---|---|
| weights in the q_j | on every cell replaced by polynomials that are larger | their values at 8 × 8 Gauss points, from the definitions |
| maximum M(x) of ∣Xc∣² | a table | the largest eigenvalue of Σβ_ix_ix_i^T at every point and 96 times |
| form at a point | formula of 909, changed by partial integration | N and Q directly from ψ, its first and second derivatives; no partial integration |
| cells | 9,789 to 14,063 per form, a fixed rule for the penalties | 12,002 (V: 11,477), penalties found by a search on every cell |
| harmonics of V | up to 5 for r < 123, then 2, 1, 0 | the same steps at slightly other radii; the harmonics that end are eliminated at every point |
| last radius | 9.57·10⁸ | 1.05·10⁹ (Lemma 14: 4.1·10⁶) |

The cell bound itself is again Lemma 2 of 909 §4. So this part does not test the mathematics of that lemma, only its use.

*From below.* The same N and Q are integrated over quintic splines: 13,464 test fields for the steady forms out to r = 10⁷, and 124 × (37 to 58) intervals with all harmonics up to 5 for V. The largest eigenvalue is a lower bound of λ.

*From above.* If N − Q/s is positive on all cells, together with the region outside (§5), then λ ≤ s. This is tried for several s.

## 3. Result

| form | needed | from test fields | from cells, for all fields |
|---|---|---|---|
| near | λ < 1 | λ ≥ 0.419 | λ ≤ 0.50 |
| box, a | λ < 1 | λ ≥ 0.483 | λ ≤ 0.52 |
| box, b | λ < 1 | λ ≥ 0.553 | λ ≤ 0.65 |
| far | λ < 1 | λ ≥ 0.456 | λ ≤ 0.85 |
| V | λ < 1 | λ ≥ 0.15 | λ ≤ 0.70 |
| Lemma 14 | λ ≤ 1.6 | λ ≥ 1.195 | λ ≤ 1.45 |

So **all six inequalities are confirmed.** For the first three the two sides are close to each other, and the room is a factor of about two. For V the test fields say that κ_S could be five times larger. There the limit is not this form but the high harmonics (§4).

For the far group the cells are less sharp. The field that decides is almost a uniform translation of the fluid out to r ≈ 10⁶, and each of the wide cells loses a little of its small energy. On a mesh with half the width s = 0.75 is positive on all cells up to the last radius, but there the rounding errors take over.

For Lemma 14 the viscous part of N is 33 times smaller than in the other forms. Rounding errors are then visible beyond r ≈ 10⁷. With the last radius 10⁹ the program finds two weakly negative directions, and on a finer mesh five. In exact arithmetic a finer mesh could only have fewer. So they come from rounding. With the last radius 4.1·10⁶ the form is positive on both meshes. The region beyond is treated by hand anyway, and this works from any radius (§5).

## 4. The other numbers of 917 §4
*The factors of the steady groups.* Lemma 5 gives q_j(v_s) ≤ t_j(1 + γ/(1−σ))y², where γ is the largest value of a function of x. The second program evaluates it at 860,000 points (`factors.py`); the first bounded it on every cell.

| group | 1 + γ/(1−σ), first program | second program |
|---|---|---|
| near | 1.0912 | 1.0146 |
| box, a | 1.0010 | 1.0004 |
| box, b | 1.1171 | 1.0192 |
| far | 1.0008 | 1.0003 |

*The harmonics |k| ≥ 6.* Lemma 6 needs ∫ην|∇g|² + c₆g² ≥ κ_S(1+γ_6²)∫wg² for all g that vanish on the cylinder. The first program found a two-dimensional function h for this. There is a simpler way: replace w by its largest value on the circle of radius r. What remains is an ordinary differential equation, and it has a positive solution. **It still has one if w is multiplied by 1.24** (`high6.py`). In two dimensions the inequality fails first at the factor 2.07. So this step alone would allow κ_S ≤ 0.058.

## 5. The region outside the last radius
Three points had to be looked at again.

**(i) The strain in V.** For r > R the first program used the reserve 0.199b² + 0.299a² (a² = ν∫|∇²ψ|², b² = ∫E|∇φ|², E = ε + ε₀, both over r > R) and dropped the strain without an estimate. The strain is not as small there as one might think.

**Lemma 1.** Let G² = ∫_{r>R}ρ^{−1.2}g² with ρ² = x² + |y|^{10/3}, D² = ∫_{r>R}r^{0.8}(∂_xg)², R ≥ 5·10⁸ and y₀ = 0.99R^{3/4}. Then for g with bounded support ∫_{r>R}r^{−2}g² ≤ y₀^{−2/3}(11G² + 63D²).

*Proof.* Where |x| ≥ |y|^{4/3} we have ρ² ≤ x² + |x|^{5/2}, so r^{−2}ρ^{1.2} ≤ |x|^{−1/2}(1 + |x|^{−1/2})^{0.6}. There |x| ≥ 0.999R, and this part is at most y₀^{−2/3}G².
Where |x| < |y|^{4/3} we have |y| ≥ y₀. Fix y. Let J be the part of the line between −|y|^{5/3} and |y|^{5/3} that lies outside the disc and is connected with x. Its length is at least 0.99|y|^{5/3}, because R is much smaller than |y|^{5/3}. Hence

 g(x)² ≤ 2·(mean of g² on J) + 2(∫_J|∂_xg|)² ≤ 3.1|y|^{1/3}∫_Jρ^{−1.2}g² + 20|y|^{1/3}∫_Jr^{0.8}(∂_xg)²,

since ρ^{1.2} ≤ 2^{0.6}y² on J and ∫_Jr^{−0.8} ≤ 10|y|^{1/3}. Multiply by r^{−2} and integrate: ∫r^{−2}dx ≤ π/|y|, and |y|^{−2/3} ≤ y₀^{−2/3}. ∎

**Lemma 2.** For r > R ≈ 10⁹ the strain term of M is at most 0.026a² + 0.025b².

*Proof.* The part 2S₁₂ψ_y∂_x(Eφ) is not in M there (917, Lemma 8). With F = Eφ the rest of −v·Sv is at most

 |S₁₁|ψ_y² + 2|S₁₂ψ_yψ_x| + 2|S₁₁ψ_yF_y| + |S|(|∇F| + |ψ_x|)².

Lemma 4 of 909 with g = ψ_y gives G ≤ 5D + 15a and D ≤ 2.46b up to terms with factors below 10⁻². In the wake |S₁₁|ρ^{1.2} ≤ 1.95·10⁻³. Outside it |S₁₁| ≤ 0.227r^{−2}, and Lemma 1 applies. For the second term use ψ_x = (φ − u₂ψ_y)/(1+u₁) and φ(θ)² ≤ min(θ,π−θ)∫φ_θ²dθ; the factor of bG is 6.8·10⁻³. In the last term |S|E ≤ 5.6·10⁻³. The other constants are below 10⁻⁴. All of them decrease with r, like r^{−0.3} or r^{−0.2} (`strainfar.py`). Add up and multiply by κ_S. ∎

So 0.27a² + 0.17b² is left. With these constants the last step of the first program was repeated, and **V stays positive.** In the second program less than one per cent of the outer terms would be enough.

**(ii) The form of Lemma 14.** Here the first program used 0.099b² for what is left outside. That is right for the constant 2 in Lemma 14, but for 1.6 it must be 0.2(1 − 1/1.6)b² = 0.075b². Repeated with 0.0747: **still positive.** For the smaller radius of the second program the same estimate gives 0.0735b² + 0.0086a².

**(iii) Lemma 6 of 909.** It bounds the outer form from below by c·ψ(R,θ₁)².
- In its proof S must be equal to y₁ on the whole left half x < 0, not only for y > y₁. Then its flux density on the circle vanishes for θ > θ₁, as the proof says, and there is no flux through the axis. The disc separates the two halves for y < y₁. K₁ and K₂ do not change.
- The term ∫R sin θ ψ_x dθ is called small there. For the second angle, θ₁ = 1.05, it is six per cent of the main term, so c is nine per cent smaller. The first program had included it. The second one, in 919, had not. I have repeated the complete elimination of 919 with it. The result is the same: 34 negative directions, and the factor 0.84637. A tenth of the outer terms would be enough (`run/A_last_step.log`).

## 6. The corrected constant b
`T917b.py` puts the proved numbers into the formula of 917 §8.
1. The table in 917 §4 lists (1 + γ/(1−σ))^{1/2}, and the text says that this belongs to t_j^{1/2}. The program multiplied t_j by it. Correct is its square.
2. The text multiplies t_j, κ_S^{−1} and β_i by 1.006, 1.006 and 1.002 to pay for the small tails of the flow. The program did not do this for κ_S, and R did not get the factor that comes from β_i.
3. The constant 2/‖Q‖₂² = 0.170927 of the Gagliardo–Nirenberg inequality had been rounded down to 0.1709.

Let P be the loss in the forms that has to be paid for. 917 and 919 need P = 2.5·10⁻³. The bound is stated for P = 4·10⁻³.

| | b ≤ | allowed ‖F(ū)‖ | 4b‖F(ū)‖ |
|---|---|---|---|
| before | 8.97·10⁵ | 2.78·10⁻⁷ | 0.732 |
| corrected, P = 2.5·10⁻³ | 9.09·10⁵ | 2.75·10⁻⁷ | 0.742 |
| **corrected, P = 4·10⁻³** | **9.13·10⁵** | **2.74·10⁻⁷** | **0.745** |

*Room.* If the t_j are lowered to what the second program proves (factors 0.5, 0.52, 0.65, 0.85, and κ_S = 0.04), then b would be about 7.3·10⁵ and 4b‖F(ū)‖ about 0.59 (`room.py`). This is not used. But it shows that the margin of 25 per cent is not the end.

## 7. Checks of the parts
- *The weights of the first program* (`compare_weights.py`): on about 10,000 of its cells, at 25 points each, its polynomials were compared with the weights of the second program. As quadratic forms in (a, b, χ) they were never smaller. The factors p of Lemma 5 were never larger. On average the weights are between 40 and 90 per cent of the polynomials, so this is where most of the room of the first program is lost. (One weight in V is smaller by 4·10⁻¹⁰, at a knot of the flow. The reserve there is 2·10⁻³.)
- *The density* (`check_formM.py`): random values for ψ and its derivatives at single points, at nine radii from 1.3 to 8·10⁶. z, v = Jz, S and the weights are then computed as vectors at 96 times of the period, from the definitions. N and the steady Q agree to 10⁻¹² or better. For V the difference in Q is at most 4·10⁻⁴ of N; it comes from the largest value of |S_l| in time, which this check takes over 96 times and the program exactly.
- *The cell bound* (`check_cellM.py`): 20 cells of all six forms, 20 random fields each. The integral of the form was always above the bound. For slowly varying fields the two agree to between 10⁻⁵ and 10⁻¹ of the diagonal part.

## 8. What this does and does not show
The six forms are now supported in the same way as condition (A): two programs, bounds from both sides, tests of the parts.

It does *not* test the way in which 917 uses the t_j, that is Lemmas 7 to 17 and the formula for b. And it does not test the lemmas on cells and on the outer region beyond what is said in §5. (While reading 917 I noted several places in Lemmas 11 to 17 that need a closer look. They belong to the check of the lemmas, which comes next.)

Two small remarks on the text of 917. In t_6 the number |∇²ζ| is the Euclidean norm of the matrix, as the proof of Lemma 10 needs it; in ddζ it is the sum of the entries. And t_10 may carry the cut-off K, since beyond 3R₂ the tensor is covered by Lemma 11. The first program has K, the second one does not, so it proves a little more.

## Files
`scripts/a920/`: `flowM.py` (flow, weights), `formM.py` (the forms at a point), `check_formM.py`, `below1.py` and `belowV.py` (test fields), `cellM.py` (cell bound), `check_cellM.py`, `above1.py` (elimination, steady forms and Lemma 14), `aboveV.py` (V), `last1.py` (last step), `factors.py`, `high6.py`, `strainfar.py`, `compare_weights.py` (the only script that reads files of the first program), `run/` (logs).
Changed: `a909/close18.py`, `a909/run917/n/T917b.py`, `a909/cellm.py` (constants for r > R), `a919/cells2nd.py` (the term in §5 (iii)).
