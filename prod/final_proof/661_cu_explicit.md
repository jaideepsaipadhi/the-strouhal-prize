# 661 — Explicit c_u for the slaved exterior contraction: c_u ≤ 0.105 (660 guessed 0.02); contraction still ~2e-2

Goal: sup_p |u_w(p)| ≤ c_u·‖Ww‖ for exterior fields w in the far box (x ≥ 200) that arise in the chain.
Split the Biot–Savart integral at |p − q| = ρ = 1.

**Far part** (|p−q| > 1): Cauchy–Schwarz against the weight,
|u_far(p)| ≤ (2π)⁻¹ (∫_{|p−q|>1, x_q≥200} |p−q|⁻² W(q)⁻² dq)^{1/2}·‖Ww‖. Polar quadrature (cu.py), sup over
p ∈ {200,300,600,1000} × {0,6,12,30}: **≤ 0.045** (attained at x = 200; 0.027 at x = 600–1000).

**Near part** (|p−q| < 1): Hölder, then Ladyzhenskaya (‖f‖₄⁴ ≤ 2‖f‖₂²‖∇f‖₂²):
|u_near(p)| ≤ (2π)⁻¹‖|·|⁻¹‖_{L^{4/3}(B₁)}‖w‖_{L⁴} = (2π)⁻¹(6π)^{3/4}·2^{1/4}‖w‖^{1/2}‖∇w‖^{1/2}
≤ 1.70·‖w‖^{1/2}‖∇w‖^{1/2}, and on x ≥ 200, W ≥ √201 ≈ 14.2, so ≤ 0.120·‖Ww‖^{1/2}‖W∇w‖^{1/2}.
Gradient from the energy identity (Re B = −νΔ): ν‖∇w‖² ≤ ‖g‖‖w‖ with g the exterior data. For the first-order field
the data are the strip outflow q and ‖w‖ ≤ X·q, so ‖∇w‖ ≤ ‖w‖/√(Xν) = ‖w‖/√(415·0.04) ≈ 0.25‖w‖ at the pessimistic X.
⇒ |u_near| ≤ 0.120·√0.25·‖Ww‖ = **0.060‖Ww‖**.

**c_u ≤ 0.105.**

## Contraction redone
δr₁/r₁ ≤ ‖B₁⁻¹∇‖·c_u·2·‖B₂⁻¹∇‖·c_u·r₁² = 73·2·38·(0.105)²·r₁² ≈ 61·r₁²·... = 5548·0.011·r₁²
≈ 61 r₁²; at r₁ = 0.017: **≈ 0.018**. Linear cross terms ≲ 1e-2 (660). Total contraction factor ≲ 0.03.
The slaved exterior closes with ~30× margin; the NK budget of 660 (margin ≈ 16×) is unchanged.

## Remaining soft spots in 660–661
- ‖B_k⁻¹∇‖ in the W-weighted norm: the energy identity carries the W-commutator (Lemma O type, ≤ η-small).
- The gradient bound uses the data size q of the FIRST-order field; for the k=2 output the data are the nonlinear
  term, which is smoother (product of two smooth packets); same bound with q → c_u r₁².
- The feedback ρ as an operator norm (657 used the spectral radius).
