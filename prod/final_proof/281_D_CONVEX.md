# 281 — Convexity of the wake distance d in the 273 truncated-weight inequality (W) (answers Referee 273 R1)

Inputs: 273 §1.1 (W), §1.2; 257 §1.2 (l.28) and §2 (l.53); 237 l.24, l.96; `scripts/a257/cg273_arb.py` l.4, l.78.
**Status: CLOSED** for R1. The proof is analytic. No number in 273 changes, and the margin 0.04 in ln B is untouched. The margin is still conditional on a_U (OPEN, 257 R3). This doc does not affect that.

## 1. Definition of d (the same d throughout)
  **d(z) := |z| − x = r − x,  z = (x, y) ∈ ℝ²**  (wake/paraboloid distance; level sets are the parabolae y² = 2d x + d²).
- 257 §1.2 (l.28) and §2 (l.53) state this d explicitly, and 273 uses 257's setting ("Setting as 257 §1.2").
- 237's d = R₀(√(1 + νη²/R₀) − 1) at x = R₀ is the same function. With η = y/√(νR₀), it equals √(R₀² + y²) − R₀ = r − x at x = R₀.
- The code's weight w = exp(β(a_y|z_y| + τ max(0, −z_x))) (cg273_arb.py l.4, l.78) matches 273's ψ.
- d is Lipschitz on ℝ² and C^∞ on ℝ² \ {0}, with ∇d = (x/r − 1, y/r). It is **not** a smoothed or piecewise object, so the referee's worry about a mollified d does not arise.

## 2. Lemma 281.1 (convexity). d is convex on ℝ², and d ≥ 0.
Proof.
- z ↦ |z| is a norm, so it is convex by the triangle inequality and homogeneity.
- z ↦ −x is linear.
- The sum of a convex and a linear function is convex.
- d ≥ 0 because |z| ≥ x. ∎

(Direct check: Hess d = Hess|z| = (1/r³)[[y², −xy], [−xy, x²]] ⪰ 0, with eigenvalues 0 and 1/r, for z ≠ 0. This is consistent with Δd = 1/r used in 257 R5.)

## 3. Lemma 281.2 (the one-sided inequality actually used in (W)).
Let p ≠ 0 and q ∈ ℝ², and put z := p − q. Then
  d(p) − d(q) ≤ ∇d(p)·z = −τ(p)z_x + (y_p/r_p)z_y ≤ τ(p)(−z_x)₊ + a_y(p)|z_y| = ψ_p(z),
with τ(p) = 1 − x_p/r_p ∈ [0, 2] and a_y(p) = |y_p|/r_p ∈ [0, 1].

Proof.
- d is convex and differentiable at p ≠ 0, so the supporting-hyperplane inequality holds globally: d(q) ≥ d(p) + ∇d(p)·(q − p). No condition on the segment [p, q] is needed, and q need not be in any cell.
- Rearranging gives the first inequality.
- For the second: −τz_x ≤ τ(−z_x)₊ because τ ≥ 0, and (y_p/r_p)z_y ≤ a_y|z_y|. ∎

Since ψ_p ≥ 0, this also gives (d(p) − d(q))₊ ≤ ψ_p(z). That is exactly the second inequality of 273 (W). The first inequality (the truncation d_L = min(d, L)) was already accepted by the referee.

**Applicability to the certified rows.**
- The points p where (W) is applied have r_p ≥ R₀ − 1 ≥ 199, so p ≠ 0 always.
- ψ_p is nondecreasing in τ and in a_y. For C_g, x_p ≥ R₀ − 0.1 > 0 gives τ(p) ≤ 1 and a_y(p) ≤ 1, so ψ_p ≤ ψ with (a_y, τ) = (1, 1). That is the certified cell row `… 13 1 1 …` (T ≤ 334.9).
- For Lemma V′, a_y ≤ 1 and τ ≤ 2 hold everywhere, which is the τ = 2 row (G_V 315.1).
- The q-side needs nothing: it enters only through d(q) ≥ d_L(q) and the hypothesis bounds |k(q)| ≤ Ke^{−βd(q)}.

## 4. Numerical sanity check (not part of the proof)
`scripts/a281/dconvex_check.py`, log `scripts/a281/dconvex_check.log`:
- 2·10⁵ random (p, z) with r_p ∈ [199, 2000], all angles, |z_x| ≤ 0.3 and |z_y| ≤ 0.2 (this covers the cell radius R_m ≈ 0.3), computed in mpmath at 50 digits.
- Every inequality in Lemma 281.2 holds, and so does the fixed-row domination for x_p ≥ 0.
- max(d(p) − d(q) − ∇d(p)·z) = −8.7e-16 < 0. The strictly negative value is the curvature term.
Run: `cd scripts/a281; python3 dconvex_check.py`.

## 5. Consequence / ledger
- 273 §1.1 (W) holds unconditionally. 273 R1 is upgraded from "PROVED modulo convexity of d" to **PROVED**.
- No re-run is needed. T ≤ 334.9 (τ = 1), T ≤ 272.1 (τ = 0), ln B < 64.04 / 64.15 and G_V 315.1 / 3.676 are all unchanged. No convex minorant or re-weighting is needed.
- Upgrade blockers still standing from Referee 273, and **not** addressed here: a_U inside δ̄ (margin 0.04 conditional on a_U + sup|w_A| ≤ 0.033 at D = 1.47), and the glue convention (256 R4).
- Suggested 273 edit (not applied): in (W), replace "d convex" with "d = r − x is convex (281.1); supporting-hyperplane inequality (281.2)".

## Referee (v62)
**ACCEPTED.** d = r − x = norm + linear, so convex; ∇d = (x/r − 1, y/r) and the supporting-hyperplane step d(p) − d(q) ≤ ∇d(p)·(p − q) are correct with z = p − q (sign checked: (x/r−1)z_x = −τz_x). Row domination τ ≤ 1 needs x_p ≥ 0, which holds for C_g points (x_p ≥ R₀ − 0.1); τ ≤ 2 for V′ is global. 273 R1 upgraded to PROVED. The 273 edit suggested in §5 should be applied; the a_U and glue blockers are unchanged.
