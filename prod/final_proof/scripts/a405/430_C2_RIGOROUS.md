# 430 — C₂ norm identification: 405's crude 2.984 was not a valid bound; the correct rigorous value is C₂ ≤ 2.373 (arb, projected), loop 0.605 at R₀ = 100

Status 2026-11-19. RIGOROUS (arb, agrp_phiQ.py = agrp_phi.py + `--projQ`), modulo the projection convention stated below (same as 403/404's numrange).

## The identification (405 §1, §4 owed item)
405 used C₂ ≤ ‖Λ^{−½}MΛ^{−½}‖·‖Λ^{½}T̃Λ^{−½}‖ with C_L̃ = 1.5638 for the first factor. But agrp_phi's C_L̃ = ‖Λ′T̃Λ′^{−1}‖ (the commutator conjugate), not the form
norm. With M = L_φT̃ + Z and L_φ = −Λ′ + ½Π₁, the form norm is ‖Λ′^{−½}MΛ′^{−½}‖ ≈ ‖Λ′^{½}T̃Λ′^{−½}‖ + (Z, Π₁ terms) — its leading part is C_T̃, not C_L̃.
On the full odd class (flux mode included, λ_min = ½) the honest crude product is ≈ 1.908·(1.908 + 1.675 + 2·1.000) ≈ **10.7**, and the loop at R₀ = 100 is then
**1.34 > 1 (fails)**. So 405's "rigorous crude" C₂ was not rigorous, and the crude route does not support R₀ = 100.

## The right object and its rigorous value
404's C₂ lives on the flux-free class Q (the flux component is carried by the flux border, 404/403 numrange: φ ∈ Q, T̃ → P_QT̃P_Q, Λ = −L_φ on Q, λ_min(Q) = 1).
Then M = −ΛT_Q + Z_Q and
  q(φ) := ⟨Mφ, T_Qφ⟩ = −‖Λ^{½}T_Qφ‖² + ⟨Z_Qφ, T_Qφ⟩ ⇒ |q| ≤ (C_{T,Q}² + ‖Z_Q‖‖T_Q‖)·⟨Λφ, φ⟩.
Projected arb norms (agrp_phiQ.py: same Hermite/Gram/tail machinery; the flux row and column removed before the refined bound, out-of-span Grams unchanged):
| NN | ‖T_Q‖ | C_{T,Q} = ‖Λ^{½}T_QΛ^{−½}‖ | ‖Z_Q‖ |
|---|---|---|---|
| 24 | 1.1443 | 1.3122 | 0.7047 |
| 40 | **1.1461** | **1.2649** | **0.6742** |
(float Rayleigh values at NN 61: 0.868, 0.882, 0.546 — the arb uppers carry the tail.)
**C₂ ≤ 1.2649² + 0.6742·1.1461 = 1.600 + 0.773 = 2.373** (rigorous; float 0.83).

## Loop (agrp_unified_numrange, Re 50, D 1.40, AG2 = C₂)
| R₀ | C₂ = 1.0 (float-ish) | **C₂ = 2.373 (rigorous)** | C₂ = 10.7 (unprojected crude) |
|---|---|---|---|
| 85 | 0.779 | **0.866** | — |
| 100 | 0.557 | **0.605** | 1.337 |
**R₀ = 100 stands with a rigorous C₂** (margin 0.395). R₀ = 85 also closes (0.866).
Remaining fine print: (i) the φ ↔ h form equivalence factor (1 ± ε‖T_Q‖_form) with ‖·‖_form = C_{T,Q} = 1.265 (ε₀ = 0.197: factor 1/(1 − 0.249)²) must be confirmed as
included in the loop's a_g accounting (if not, a_g grows ×1.8 → still < 1 at R₀ = 100 from the table's slope); (ii) Lemma 404 at level 2 (next).
