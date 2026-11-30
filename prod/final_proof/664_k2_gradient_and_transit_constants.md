# 664 — k=2 gradient bound; explicit transit-domination constants on the box x ≥ 200

## k=2 field (data = nonlinear term)
B₂v₂ = ∇·(u₁w₁) (weighted). Test with v₂ and move the divergence across:
ν‖∇v₂‖² ≤ |⟨u₁w₁, ∇v₂⟩| + 5.2e-3‖v₂‖² (663), so ‖∇v₂‖ ≤ 1.05·c_u r₁²/ν.
With ‖v₂‖ ≤ ‖B₂⁻¹∇‖c_u r₁² = 55·c_u r₁², the gradient ratio is ‖∇v₂‖/‖v₂‖ ≤ 1.05/(55ν) ≈ 0.48 (k=1 used 0.25).
c_u for w₂: 0.045 + 0.12·√0.48 ≈ 0.128.
Back-reaction on k=1: ‖u₂w₁ + u₁w₂‖ ≤ (0.128 + 0.119) r₁r₂, against 2·0.119 assumed in 663 (+4%).
**Self-interaction ≈ 0.050.**

## Transit domination on x ≥ 200, explicit (636's steps with the box's own numbers)
Free-Oseen comparison along the wake, t* ≥ x ≥ 200, ν = 0.04, wake-centre deficit d(200) = 0.14 (U_b = 0.86 at
x = 200; it decreases downstream):
| term | 636 (x ≥ 2600) | here (x ≥ 200) |
|---|---|---|
| Jacobian (1 − d)⁻¹ | 1.040 | 1.163 |
| frozen variance σ_t/t*, σ_t = √(2νt*)/(1−d) | 0.02 | 4.65/200 = 0.023 |
| quadratic phase kΩ·½|δ′|σ_t², δ′ ≈ d/(2x) | 3e-3 | 0.383·0.5·3.5e-4·21.6 = 1.4e-3 |
| HF part (635, second order) | 4e-6 | ≲ 1e-5 |
| window tail, K = 4 | e^{−8} = 3.4e-4·peak (absolute) | same |
Pointwise: |G_δ| ≤ 1.163·1.025·|G_free| + 3.4e-4·peak ⇒ factor **1.19** (+ absolute tail, ≤ 1% of the L¹ mass).
Lifting with the W-weighted Schur test (646: 235 for |E₁|): ‖A_tr⁻¹‖ ≤ 1.19·235·1.01 ≈ **283**
(k=2: 1.19·53 ≈ 63).

## Effect on the slaved contraction
C₁ = 283 (was 215): r₁ ×1.32, ‖B₁⁻¹∇‖ ×1.15, ‖B₂⁻¹∇‖ ×1.09.
Self-interaction 0.050·1.32²·1.15·1.09 ≈ **0.11**; with linear cross terms, contraction ≈ 0.12. Closes.
NK: unchanged (the exterior is slaved; b_n·1.04 ≈ 9.4, margin ≈ 14×).

## What is now left in item 6
Only standard write-up: the Gaussian-window estimates are textbook, the Schur lift is a quadrature with a
rigorous majorant (needs interval arithmetic, as for 622's C_k^W), and the energy/commutator steps are done
(663–664). No open mathematical step remains on the exterior side; the numbers have ≥ 8× slack in the exterior
contraction and ≈ 14× in the NK condition.
