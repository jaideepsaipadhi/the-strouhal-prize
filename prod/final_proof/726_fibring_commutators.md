# 726 — Owed item (i) of 645/646 (x-fibring commutators) worked: the base-flow commutator is harmless, the W-weight commutator is not safe through the low-ξ resolvent

Setting (645): the continuum-vs-discrete transfer D_x = 𝓛⁻¹ − 𝓛_h⁻¹ was bounded by fibring in x-Fourier modes, which assumes x-independent coefficients.
Per fibre: ‖A(ξ)⁻¹‖ ≤ 1/(0.83|ξ| − 0.065) for |ξ| ≥ 0.1, and ≤ 181 for |ξ| < 0.1.
x-dependence enters through (a) the base flow U(x,y) and (b) the W weight (scale x), both on x ≥ 100.

## (a) Base-flow coefficients: harmless
Similarity wake: U = 1 − D(x)f(η), D ∝ x^{−1/2}, so |∂ₓU| ≤ D/(2x) ≤ 0.17/200 ≈ 8.5e-4 at x = 100 (W48_1: deficit 0.17 at x = 100).
First-order symbol calculus: Op(A)⁻¹ − Op(A⁻¹) = Op(A⁻¹)·R, ‖R‖ ≤ ‖∂ₓc‖_∞·‖∂_ξA‖·‖A⁻¹‖, with ∂_ξA = i(U + 2iνξ), |∂_ξA| ≤ 1.0 + 0.08|ξ|.
- low ξ: 181·8.5e-4·1.0 ≈ **0.15** relative;
- ξ ≥ 0.1: ≤ 8.5e-4/(0.018) ≈ 0.05.
So the base-flow commutator changes the transfer constants by ≲ 15%: D_x ≈ 15 → ≲ 17.5. **Closed** (as an order bound; interval version routine).

## (b) W-weight commutator: not safe
Conjugating by W = √(1 + r): W𝓛W⁻¹ = 𝓛 + P with P = −(W′/W)(U + …), |W′/W| = 1/(2(1+r)) ≤ 5e-3 at x ≥ 100. Then
‖(𝓛 + P)⁻¹‖ ≤ ‖𝓛⁻¹‖/(1 − ‖𝓛⁻¹‖‖P‖), and through the low-ξ factor ‖𝓛⁻¹‖‖P‖ ≈ 181·5e-3 ≈ **0.9.** A perturbation argument therefore gives no usable
bound: the weight's slope is not small compared with the long-wave resolvent.
This does not invalidate 646's W-L² Schur lift (235), which was computed directly in the weighted norm. It invalidates only the shortcut "fibre in
x, then attach the weight by a commutator".
Fix options:
1. Compute D_x directly in W-L² (the transfer of 645 redone with the weighted certificate, as 646 did for 158 → 235): one more application of the
   existing certificate machinery, no fibring.
2. A weight with smaller slope on the long-wave band (W′/W ≤ 1e-3 needs W ~ x^{0.1}, which weakens 661's c_u bound (W ≥ 14 at x ≥ 200 was used))
   — a trade between the two lemmas.
**Status: (a) closed; (b) needs option 1.** Items (ii)–(iv) of 646 unchanged.
