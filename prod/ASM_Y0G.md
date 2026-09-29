# ASM_Y0G — the ASM_RBWA §4 gauge caveat (item asm-y0-gauge, prefix asm_y0g_)   [round 1, awaiting referee]
Pure mathematics. No runs, no MORNING_RUNS entry.
Setting: R1, Y0 = inf{ sup W²|G| : ∇·G = g0 }, W² = (1+r)(1+s), s = r−x1, |∇log W| ≤ 3/2 (ASM_EWH). X is a product space: ω0 and ψ0 are independent components (e = weighted C^α norm of ω0 with weight w_e, a0 = weighted C^α norm of ∇ψ0 with weight w_a). The Lipschitz/Z2 bound needs the bilinear estimate
  (B)  ‖∇·(ω u)‖_{Y0} ≤ C_B e(ω) a0(u),  u = ∇^⊥ψ, with ω and ψ taken from independent elements of X.

## 1. Verdict on the claim
As stated, the claim is NOT PROVED: the sign of ω0u2 across [L/2,L]×[−√L,√L] for the Oseen responses is still unknown. It is also NOT NEEDED. The conclusion it was meant to support is PROVED below using an explicit test pair on a unit square, with no sign hypothesis. The caveat was a problem with the choice of test fields, not a real obstruction.
Correction to the heuristic: a flux that is coherent (one sign) over supp φ is exactly what re-gauging CAN remove, because ∫∇φ = 0 for compact φ and a constant G has ∇·G = 0. What the duality detects is the drop of G at the edge of its support. §2 uses this directly.

## 2. Lemma (gauge-proof lower bound) [PROVED]
Take L ≥ 8 and x0 = (L,0). Let θ(t) be the piecewise-linear bump with θ = 1 on |t| ≤ 1/4, θ = 0 on |t| ≥ 1/2, |θ'| ≤ 4. Put β(x) = θ(x1−L)θ(x2), and set
  ψ = β·(x1−L),   ω = L^{-1/2}β,   G = ω∇^⊥ψ,   g = ∇·G.
(i) Exact identity: ∫G2 dx = L^{-1/2}∫β ∂1((x1−L)β) = L^{-1/2}(∫β² + ½∫(x1−L)∂1β²) = ½L^{-1/2}∫β² ≥ L^{-1/2}/32, since β = 1 on a square of area 1/4. (If the sign convention for ∇^⊥ is the other one, G2 flips sign and the absolute value is unchanged.)
(ii) Test function: φ = x2·Θ, with Θ(x) = θ̃(x1−L)θ̃(x2), θ̃ = 1 on |t| ≤ 1/2, 0 on |t| ≥ 1, |θ̃'| ≤ 2. Then ∇φ = e2 on supp G, so ∫gφ = −∫G·∇φ = −∫G2. And ∫|∇φ| ≤ ∫Θ + ∫|x2||∇Θ| ≤ 4 + 12 = 16.
(iii) Duality: for ANY representation G' with ∇·G' = g, |∫gφ| = |∫G'·∇φ| ≤ sup W²|G'| · ∫|∇φ|W^{-2}. On supp φ we have r ≥ L−√2, so W² ≥ 1+r ≥ L−1. Taking the infimum over G':
  ‖g‖_{Y0} ≥ (L^{-1/2}/32)·(L−1)/16 = (L−1)/(512√L)  ~  √L/512.
Every gauge G+∇^⊥χ is covered, because the pairing ∫gφ does not depend on G.
(iv) Input norms: supp ω, ψ ⊂ Q = x0+[−½,½]², and |∇ψ| ≤ 1 + ½·4√2 ≤ 3.9. Both ω and ∇ψ are Lipschitz, so their C^α parts are O(1). Put w_e* := sup_Q w_e and w_a* := sup_Q w_a, and assume the weights are log-Lipschitz (as W and Ŵ are, with constant 3/2). Then
  e(ω) ≤ c1·L^{-1/2}·w_e*,  a0(u) ≤ c2·w_a*,  with c1, c2 absolute (≤ 1 + e^{3/4}·(Lip const), not optimized).

## 3. Consequence [PROVED given the forced weight bounds]
Combining (iii) and (iv), (B) requires C_B ≥ (L−1)/(512·c1c2·w_e*·w_a*). Suppose A: Y0 → (e,a0) is bounded. Then §4 of ASM_RBWA forces, near the axis point (L,0):
  w_a* = O(1)  (N57V, accepted, log 832);  w_e* = O(√L)  (ASM_RBWA §4 bullet 2).
With these, C_B ≳ √L/512 → ∞. So for every (e,a0) weight pair that makes A bounded, the bilinear j=0 row into sup-flux Y0 is unbounded. The gauge caveat of ASM_RBWA §4 is REMOVED.
Scope and remaining dependency:
- The only input that is still not fully written out is w_e* = O(√L) (RBWA §4 bullet 2, the N57B sector bound with sign alignment). Note that it is needed only on Q, a unit square, and log-Lipschitz weights move it from (L,0) to Q at a cost of e^{3/2}. If instead w_e could be ≳ L, (B) would survive this test.
- The statement concerns the bilinear (Z2/Lipschitz) row, where ω and u are independent. It does not claim that DN at the orbit is unbounded. In the Oseen splitting the orbit factor is ū − e1 ~ L^{-1/2} in the wake, and the same test then gives an O(1) ratio.
- The wake-box sign question (ω0u2 over [L/2,L]×[−√L,√L] for Oseen responses) stays OPEN. It is irrelevant to this conclusion.

## Status
| piece | status |
|---|---|
| Explicit pair with ‖∇·(ωu)‖_{Y0} ≥ (L−1)/(512√L) for all gauges | PROVED |
| Sign of ω0u2 across the wake box | NOT PROVED, not needed |
| "No (e,a0) pair works for sup-flux Y0 (k=0, j=0 bilinear row)" | PROVED modulo w_e = O(√L) on a unit square (RBWA §4 bullet 2) |
Recommendation, unchanged from RBWA: change Y0 at k=0 (moment / slice-mean seminorms), not the X weights.
