# mid_fixs_wall — the wall constraint in X and C_BS on Fix(S) for even k (MIDDLE team, Sept 25)
Pure mathematics. No computation was run, and nothing was proposed for MORNING_RUNS.
This file fixes the two referee objections to MID_NORMS N3 (MIDDLE_LOG, items 1 and 2).

## F1. X with the wall built in [PROVED]
**Definition.** X₀ = { x = (ψ_k, ω_k, Ω, D) ∈ X : ψ_k(1, θ) = 0 for all k, θ }. The norms are those of MID_NORMS; a_k is a seminorm on ψ_k.
On X₀, a_k is a norm, because ∇ψ_k = 0 together with ψ_k|_{r=1} = 0 forces ψ_k = 0. X₀ is closed in X: the trace at r = 1 is continuous under sup|∇ψ| on bounded r. So X₀ is Banach.

**Gauge legitimacy.** The flow sees only ∇ψ, through u = ∇^⊥ψ, and through ω. On the wall, the no-slip rows are ψ = c(t) (constant in θ) and ∂_rψ = 0.
- For even k, Fix(S) makes ψ_k odd in θ, so c_k = 0 automatically.
- For odd k, ψ_k is even in θ, and c_k(t) can be nonzero. This was the gap in the old N3(b), which contradicted N4.
Replacing ψ by ψ − c(t) leaves u, ω and every row of F unchanged:
- the rows involve only ∇ψ, Δψ and ω;
- the DtN rows act on ψ − (the wall constant), since the DtN of a constant is 0 in the decaying class;
- the wall row "ψ constant in θ" becomes "ψ = 0".
The subtraction commutes with S, because a constant is even in θ and so sits in the odd-k slot. The map is therefore an isometry of the solution sets modulo the gauge, and X₀ ∩ Fix(S) is S-invariant.
This relocates the far-field additive constant, which the norm and the equations do not see. That is exactly why fixing the gauge at the wall costs nothing.

**NK compatibility.** Let T(x) = x − A F(x). The row "ψ|_{r=1} = 0" is deleted from Y, because it holds identically on X₀. We need three things.
- (i) x̄ ∈ X₀. Redefine x̄ by ψ̄ − ψ̄(1, ·), which subtracts a constant-in-r function of (θ, t); for odd k the wall trace is a constant in θ, and for even k it is 0. In the Chebyshev basis this is an exact change of the T₀ coefficient. This does not change F(x̄) (gauge).
- (ii) A: Y → X₀. **Sufficient condition (discrete, checkable exactly):** the finite block A_N is the inverse, or approximate inverse, of the truncated DF with the Dirichlet wall row present, and the tail part of A is diagonal in modes that vanish at r = 1. In that case the wall trace of A y equals the wall-row entry of y, which is 0 for y ∈ Y.
  If a given A_N does not have this property, then with P ψ = ψ − ψ(1, ·) the shift is gauge-trivial, and ‖PA‖ = ‖A‖, **only when the wall trace of Ay is constant in θ** (for each k). A θ-dependent trace needs P ψ = ψ − η(r)·ψ(1, θ), with a cutoff η(1) = 1. That costs ‖P‖ ≤ 1 + C_η: on the wall, |∂_θψ| ≤ a_k/√2 bounds the oscillation of the trace by π a_k/√2, and C_η depends on η. **This changes the Z bound.**
  So the version that loses nothing is: A_N is assembled with the Dirichlet wall row present, and the wall trace of A y equals the wall entry of y.
- (iii) The ball B(x̄, h) ∩ X₀ is closed and convex, T maps it into X₀ by (i) and (ii), and the Kantorovich contraction argument runs verbatim in X₀.
**Status:** (i) and (iii) are PROVED. (ii) is PROVED at no cost IF A_N has the wall-row property, and at the cost 1 + C_η otherwise. Which case holds is a check on how the forward team assembles A_N. It is **named, not run**, and is OPEN.

## F2. Restated √2 − 1 bound [PROVED]
For every k and every x ∈ X₀ (no parity assumption), sup_{r≥1} |ψ_k|/r ≤ (√2 − 1)·a_k.
Proof: ψ_k(1, θ) = 0 and |∂_rψ_k| ≤ a_k/W ≤ a_k(1+r)^{−1/2}, because W = √(1+r)√(1+r−x₁) ≥ √(1+r). So |ψ_k(r, θ)| ≤ 2a_k(√(1+r) − √2).
The function f(r) = 2(√(1+r) − √2)/r peaks where f′ = 0. At r* = 2 + 2√2, √(1+r*) = 1 + √2, so f(r*) = 2/(2(1+√2)) = √2 − 1. f → 0 at r = 1 and as r → ∞. ∎
This replaces MID_NORMS N3(b). The wrong justification "ψ_k odd in θ for all k" is withdrawn; the constant is unchanged.

## F3. C_BS on Fix(S) for even k: FINITE [PROVED, constant not explicit]
Claim: let ω be odd in x₂ with |ω| ≤ W⁻³ on D = {r ≥ 1}. Let ψ solve Δψ = −ω in D, with ψ|_{r=1} = 0 and ∇ψ → 0. Then sup W|∇ψ| ≤ C_BS, with C_BS < ∞ absolute.
This applies to every even k on Fix(S), including k = 0 when k = 0 carries the W³ weight. For k = 0 with MID_NORMS' weaker weight W¹, it is not settled here.
Contrast: for odd k (ω even in θ) C_BS = ∞, by MID_NORMS N3(a); that counterexample is even in θ, so it is valid there.

**Proof.** Extend ω by 0 into r < 1 and let u_f = K∗ω, with K(z) = z^⊥/(2π|z|²). Then u = u_f + ∇^⊥h, where h is the harmonic wall correction.

Step 1 (dipole kernel). By oddness, u_f(x) = ∫_{y₂>0}[K(x−y) − K(x−y*)]ω(y) dy, where y* = (y₁, −y₂). The exact inversion identity |a/|a|² − b/|b|²| = |a−b|/(|a||b|) gives
  |u_f(x)| ≤ (1/2π)∫_{y₂>0} 2y₂|ω(y)| / (|x−y||x−y*|) dy.
Since u_f of odd ω has |u_f(x₁, −x₂)| = |u_f(x₁, x₂)|, and W is even (N1(b)), take x₂ ≥ 0. Then |x−y*| ≥ |x−y|.

Step 2 (weight integrals). Write s = 1 + |y| − y₁, so W² = (1+|y|)s. Two exact integrals:
- ∫₀^{2π}(1 + r(1−cos θ))^{−3/2} dθ ≍ r^{−1/2} (MID_NORMS N3(a));
- ∫₀^{2π}|sin θ| r (1 + r(1−cos θ))^{−3/2} dθ = 4[1 − (1+2r)^{−1/2}] ≤ 4. Substitute v = r(1 − cos θ).
So the dipole density M(r) := ∫|y₂|W⁻³ r dθ ≤ 4r(1+r)^{−3/2} ≤ 4r^{−1/2}.
The wake carries the dominant √r-growth of the cumulative moment: ∫^R M ≲ 8√R.
The area of {σ ≤ s < 2σ} ∩ {R/2 ≤ |y| ≤ 2R} is ≲ R^{3/2}σ^{1/2}.

Step 3 (split, |x| = R ≥ 4; for R < 4 the integral is bounded by the same estimates with R ≍ 1). The target is |u_f(x)| ≲ W(x)⁻¹ ≍ (R s_x)^{−1/2}.
- (I) |y| < R/2: |x−y|, |x−y*| ≥ R/2, so the contribution is ≲ R⁻²∫_{|y|<R/2} y₂W⁻³ ≲ R⁻²·√R = R^{−3/2} ≤ C R⁻¹ ≲ W(x)⁻¹, because W ≤ √2(1+R).
- (II) |y| > 2R: |x−y|, |x−y*| ≥ |y|/2, so the contribution is ≲ ∫_{2R}^∞ M(r) r⁻² dr ≲ R^{−3/2}.
- (III) R/2 ≤ |y| ≤ 2R. Use |K(x−y) − K(x−y*)| ≤ 1/(π|x−y|) and |ω| ≤ (1+|y|)^{−3/2}s^{−3/2} ≲ R^{−3/2}s_y^{−3/2}. It remains to show J := ∫_{III} s_y^{−3/2}|x−y|⁻¹ dy ≲ R s_x^{−1/2}.
  - (A) s_y ≥ s_x/c. Use ∫f/|x−y| ≤ 2(π‖f‖_∞‖f‖₁)^{1/2}, with ‖f‖_∞ ≤ (s_x/c)^{−3/2} and ‖f‖₁ ≲ Σ_{σ≥s_x/c dyadic} σ^{−3/2}R^{3/2}σ^{1/2} ≲ R^{3/2}/s_x. This gives J_A ≲ R^{3/4}s_x^{−5/4} ≤ R s_x^{−1/2}, because s_x ≥ 1.
  - (B) s_y < s_x/c, with c = 64. If s_x ≤ c, then (B) is empty. Otherwise x₂² = (|x| − x₁)(|x| + x₁) ≥ (s_x − 1)R ≥ R s_x/2, and y₂² ≤ (s_y − 1)(2|y|) ≤ 4R s_x/c = R s_x/16. So x₂ − y₂ ≥ (1/√2 − 1/4)√(R s_x), hence |x−y| ≳ √(R s_x). Summing over dyadic shells σ ∈ [1, s_x/c]: J_B ≲ Σ σ^{−3/2}R^{3/2}σ^{1/2}/√(R s_x) ≲ R s_x^{−1/2}.
  So W(x)|u_f(x)| ≤ C uniformly.

Step 4 (wall correction). h is harmonic in D with h = −ψ_f on r = 1. ψ_f is odd, so h = Σ_{n≥1} c_n r^{−n} sin nθ; the log term and the constant are even, so they are absent.
Uniqueness in the class ∇h → 0: the only odd harmonic with zero trace is a multiple of x₂(1 − r⁻²), whose gradient does not decay, so it is excluded.
|ψ_f| and |∇ψ_f| on the annulus 1 ≤ r ≤ 3 are bounded by Step 3's bounds on |u_f|, together with ψ_f(x₁, 0) = 0 (oddness): |ψ_f| ≤ |x₂|·sup|u_f|.
Interior/boundary estimates for the exterior Poisson kernel give |∇h| ≤ C(‖ψ_f‖_{C^{1,α}(r=1)})·r⁻². The C^{1,α} norm on the wall is bounded because ω ∈ L^∞; this is the Newtonian potential Hölder estimate. Therefore W|∇h| ≤ √2(1+r)·C r⁻² ≤ C′.
Together, sup W|∇ψ| ≤ C_BS·sup W³|ω|. ∎

**Remarks.**
- The mechanism is that oddness converts the log-divergent mass (N3(a)) into a dipole moment. The wake's dipole moment grows only like √R, and its field decays like R^{−3/2} ≤ W⁻¹.
- The constant is finite but NOT computed. Nothing in NK needs it, because X carries ∇ψ (MID_NORMS N3(a) consequence, which is unaffected).
- If someone wants an explicit C_BS for even k, it is a hand-computable sum of the constants in Steps 3–4. No computation is warranted.

## Verified vs estimated
- Verified by hand: F1, F2, and F3's structure and exponents. The exact integral ∫|sin θ| r(1+r(1−cos θ))^{−3/2} dθ = 4[1 − (1+2r)^{−1/2}] follows by substitution.
- Not explicit: C_BS in F3 (proved finite; the ≲ constants are unevaluated).
- OPEN, named check (not run): whether the forward team's A_N maps into X₀. If it does not, P costs 1 + C_η in Z.
