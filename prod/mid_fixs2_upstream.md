# mid_fixs2_upstream — patches to mid_fixs_wall.md F3 (MIDDLE team, Sept 25)
Pure mathematics. Nothing was run, and nothing was proposed for MORNING_RUNS (no computation is needed).
Notation follows mid_fixs_wall.md F3: R = |x| ≥ 4, s = 1 + |y| − y₁, s_x = 1 + R − x₁, c = 64, |ω| ≤ W⁻³, M(r) ≤ 4r(1+r)^{−3/2} ≤ 4r^{−1/2}.

## P1. Step 3(B): what the gap is
In Step 3(B), the bound x₂² = (R − x₁)(R + x₁) ≥ (s_x − 1)R uses R + x₁ ≥ R, which holds only when x₁ ≥ 0.
For x₁ < 0 (upstream), R + x₁ can be close to 0 (near the negative x₁-axis), so the transverse separation |x − y| ≳ √(R s_x) fails. **Case (B) is replaced by (B+) and (B−):**
- **(B+) x₁ ≥ 0:** the original argument, unchanged.
- **(B−) x₁ < 0:** the new argument below.

## P2. Case (B−), x₁ < 0 [PROVED]
The only facts needed are s_x = 1 + R − x₁ ∈ [1 + R, 1 + 2R], so s_x ≍ R and the target R s_x^{−1/2} ≍ R^{1/2}.

1. **The points y in (B) lie downstream.** y ∈ (B) means s_y < s_x/c ≤ (1 + 2R)/64, and R/2 ≤ |y| ≤ 2R. Then
   y₁ = |y| + 1 − s_y > R/2 − (1 + 2R)/64 ≥ R/2 − 9R/256 > R/3, using 1 ≤ R/4.
2. **The separation is of order R.** Since x₁ < 0 < y₁, |x − y| ≥ y₁ − x₁ > R/3.
3. **The sum over shells.** Use the dyadic shells σ ∈ [1, s_x/c]. On each shell, s_y^{−3/2} ≤ σ^{−3/2}, and the area is ≲ R^{3/2}σ^{1/2}. This area bound holds for all σ: for σ ≥ R the trivial bound R² ≤ R^{3/2}σ^{1/2} applies. So
   J_B ≤ (3/R) Σ_σ σ^{−3/2}·R^{3/2}σ^{1/2} = 3R^{1/2} Σ_{j≥0} 2^{−j} ≤ 6·C_area·R^{1/2}.
4. **The comparison with the target.** R^{1/2} ≤ √2 · R(1 + 2R)^{−1/2} ≤ √2 · R s_x^{−1/2}, using 1 + 2R ≤ 2R·(9/8) for R ≥ 4. So J_B ≲ R s_x^{−1/2}.

This is the same bound as (B+), so Step 3's conclusion W(x)|u_f(x)| ≤ C holds for all x with R ≥ 4. The dyadic sum is geometric in both cases, so there is no log R loss.

Remarks:
- (B−) is not vacuous only when s_x > c, that is, R ≳ 32. For smaller R, the "R < 4 / R ≍ 1" clause absorbs the constants.
- Cases (I), (II) and (A) never used the sign of x₁, so they are unchanged.

## P3. Step 4: ψ_f = G∗ω is well defined for odd ω [PROVED]
Here G(z) = −(1/2π) log|z|. For even ω the integral ∫ log|x − y| ω dy diverges: the mass ∫|ω| ~ ∫ r^{−1/2} dr = ∞, as in MID_NORMS N3(a). For odd ω it converges, because of the following argument.

**Symmetrized form.** Define
  ψ_f(x) := (1/2π) ∫_{y₂>0} L(x, y) ω(y) dy,  with L(x, y) = log(|x − y*|/|x − y|) = ½ log(1 + 4x₂y₂/|x − y|²).
The last equality is exact, because |x − y*|² − |x − y|² = 4x₂y₂.

**Absolute convergence.** Fix x. Split the integral at |y| = 2|x|.
- **Near part, |y| ≤ 2|x|.** Here |ω| ≤ 1, and |L| ≤ |log|x − y|| + |log|x − y*|| + O(log(1 + |x|)). This is locally integrable, since log is L¹_loc in 2D. So the near part is finite.
- **Far part, |y| > 2|x|.** Here |x − y| ≥ |y|/2, and log(1 + t) ≤ t gives
  |L| ≤ 2|x₂|y₂/|x − y|² ≤ 8|x| y₂/|y|² ≤ 4 y₂/|y|.
  So the far part is ≤ (4/2π) ∫_{r>2|x|} ∫ y₂|ω| dθ dr ≤ (2/π) ∫_{2|x|}^∞ M(r)/r dr.
  This is finite because ∫_1^∞ M(r)/r dr ≤ ∫_1^∞ 4r^{−3/2} dr = 8.
  The sharper form of the same bound, using 8|x|y₂/|y|², gives a far part ≤ (4|x|/π) ∫_{2|x|}^∞ M(r) r^{−2} dr ≲ |x|^{−1/2}.

**Properties used in Step 4.**
- (a) ψ_f(x₁, 0) = 0, because L(x, y) = 0 when x₂ = 0. ψ_f is also odd in x₂, because L(x*, y) = −L(x, y).
- (b) Δψ_f = −ω in the sense of distributions on ℝ², where ω is extended by 0 into r < 1. On each compact set, write ψ_f = G∗(ωχ) + (a harmonic remainder). Here χ is a cutoff equal to 1 on a large ball, and the remainder is the far integral. That far integral is C^∞ in x, since the dominations above hold uniformly for x in the compact set and extend to all x-derivatives, for example |∇_x L| ≲ y₂/|y|².
- (c) ∇^⊥ψ_f = u_f. Differentiating under the integral is justified by the domination |∇_x L| ≤ 2y₂(|x − y|⁻¹|x − y*|⁻¹)·(const), which is exactly the Step 1 kernel whose integral Step 3 bounds. Hence the Step 3 estimates apply to ∇ψ_f.
- (d) ψ_f ∈ C^{1,α} on 1 ≤ r ≤ 3, with a norm bounded by an absolute constant. The near part is the Newtonian potential of a bounded function; the far part is smooth, by (b). So the trace −ψ_f|_{r=1} used for h in Step 4 is well defined and C^{1,α}, which closes the Step 4 argument as written.

## Verified vs estimated
- Verified by hand:
  - the exact identity |x − y*|² − |x − y|² = 4x₂y₂;
  - y₁ > R/3 in (B−), with the explicit constant check 1/2 − 9/256 > 1/3;
  - the dyadic geometric sum;
  - ∫_1^∞ M/r ≤ 8.
- Not explicit: C_area and the other ≲ constants. As in F3, C_BS is proved finite but has not been evaluated.
- With these patches, F3 has no remaining gap known to me. The OPEN item of mid_fixs_wall (whether A_N maps into X₀) is unaffected.
