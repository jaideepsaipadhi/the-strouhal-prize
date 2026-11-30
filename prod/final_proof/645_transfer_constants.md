# 645 — Explicit constants for the grid→continuum gap of the transport operator; k=1 continuum ≤ ~197

dx=1 certificate: estimate 157.5, but the LDL ran out of memory (killed). Usable certificates: dx=1.5/dy=0.75 → 158.2,
dx=2/dy=0.5 → 158.4 (638). Exact frozen symbol gap at h_x=1.5 is 13.0 (symb2.py).

Envelope operator (phase-factored, kΩ+Uκ=0):
A = (U+δ)∂ₓ + V∂_y + iκδ − ν(∂ₓ+iκ)² − ν∂_y²,  sup|δ| ≤ 0.17, |V| ≤ 0.004, |∂_yδ| ≲ 0.05, |∂ₓδ| ≲ 1e-3 (x ≥ 100).
Key structural fact: since div u_W = 0 and iκδ is anti-Hermitian, **Re A = −νΔ_κ exactly** (unweighted form;
the W weight adds the Lemma-O commutator, ≤ η-small).

Split the gap D = A⁻¹ − A_h⁻¹ into the x-discretization part D_x and the y-part D_y.

## D_y (y stencil)
ν(∂_y² − D2_y) = (νh_y²/12)·∂_y² M ∂_y², ‖M‖ ≤ 1 (exact: 1−(sin(θ/2)/(θ/2))² ≤ θ²/12).
So ‖D_y‖ ≤ (h_y²/12ν)·‖ν∂_y²A⁻*‖·‖ν∂_y²A_h⁻¹‖.
Maximal regularity in y, from Re⟨Au, −∂_y²u⟩ = ν‖∇∂_yu‖² + commutators ([∂_y, u_W·∇], [∂_y, iκδ]):
ν‖∂_y²u‖² ≤ ‖f‖‖∂_y²u‖ + ‖∂_yu_W‖_∞‖∇u‖‖∂_yu‖ + κ‖∂_yδ‖_∞‖u‖‖∂_yu‖,
with ‖u‖ ≤ 181‖f‖ and ν‖∇u‖² ≤ ‖f‖‖u‖ ⇒ ‖∇u‖ ≤ 67‖f‖. Gives ‖ν∂_y²A⁻¹‖ ≤ 4.3, and the same for the adjoint and the
discrete operator (summation by parts, with 158 in place of 181).
**‖D_y‖ ≤ 38.5 h_y²**: 21.7 at h_y = 0.75, 9.6 at h_y = 0.5.
(Symbol value ≈ 0; the energy route over-counts, but it is rigorous.)

## D_x (x stencil): fibre in ξ
Freeze the slow x-dependence (commutator ≤ C|∂ₓδ| ~ 1e-3·181² h-independent piece → absorbed below,
to be written out). Then A = ∫⊕A(ξ)dξ with A(ξ) a y-operator, and D_x(ξ) = A(ξ)⁻¹ e(ξ,y) A_h(ξ)⁻¹, where
|e| ≤ (U+δ)|ξ − sin(ξh)/h| + ν|x-stencil defect| ≤ 1.0·h²|ξ|³/6 + O(νh²ξ⁴).
Per-fibre resolvent bounds:
- numerical range: Im⟨A(ξ)u,u⟩ ≥ (0.83|ξ| − 0.065)‖u‖², so ‖A(ξ)⁻¹‖ ≤ 1/(0.83|ξ| − 0.065) for |ξ| ≥ 0.1;
- |ξ| < 0.1: ‖A(ξ)⁻¹‖ ≤ 181 (global bound).
Hence sup_ξ‖D_x(ξ)‖ ≤ max( 181²·h²(0.1)³/6, sup_{ξ≥0.1} (h²ξ³/6)/(0.83ξ−0.065)² ) ≲ 5.5h² + 0.8h.
**‖D_x‖ ≲ 15** at h_x = 1.5, 26 at h_x = 2 (frozen-symbol values 13.0 / 21.8: this estimate is tight).

## Total, k=1
| certificate | ‖𝓛_h⁻¹‖ | D_x | D_y | production transfer | continuum ‖𝓛₁⁻¹‖ ≤ |
|---|---|---|---|---|---|
| dx=1.5, dy=0.75 | 158.2 | 15 | 21.7 | ~2 | **≈ 197** |
| dx=2, dy=0.5 | 158.4 | 26 | 9.6 | ~2 | ≈ 196 |
Per period: 197/16.4 ≈ 12.0 → b ≈ 12–15, budget ceiling ~25: **margin ≈ 1.7–2×.**
The cheapest improvement is a dx=1.5/dy=0.5 certificate (memory permitting): ≈ 158 + 15 + 9.6 + 2 ≈ 185.

## Still owed for this line
(i) the ∂ₓδ commutator in the fibring (small, needs writing out); (ii) the W-weight commutators in the energy
identities (Lemma O type); (iii) the "production transfer ~2" turned from a grid observation into a bound
(it is smoothing, so it gets the same symbol treatment with an extra |ξ|⁻¹); (iv) the 181 itself rests on the
transit-time lemma constants (634–637).
