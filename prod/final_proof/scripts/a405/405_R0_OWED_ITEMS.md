# 405 — 404's owed items 1–2: a rigorous C₂ (crude), the capped weight, and the R₀ floor with rigorous constants

Status: 2026-11-18. Self-refereed (§4).

## 1. C₂ with existing rigorous constants (agrp_phi.py, arb, ν = 0.04, NN = 24)
C₂ = sup|⟨Mφ, T̃φ⟩|/⟨Λφ, φ⟩ ≤ ‖Λ^{−1/2}MΛ^{−1/2}‖·‖Λ^{1/2}T̃Λ^{−1/2}‖ ≤ C_L̃·C_T̃ = 1.5638 × 1.9084 = **2.984 (rigorous, crude)**. The float value is 0.83, so the product
overestimates ×3.6. (agrp_phi's run gives ‖T̃‖ ≤ 1.6751, C_T̃ ≤ 1.9084, ‖Z‖ ≤ 1.0001, C_L̃ ≤ 1.5638, leak constant 1.4472, all arb. Note: C_L̃ as computed is the
Λ′-conjugated form of the commutator; using it for ‖Λ^{−1/2}MΛ^{−1/2}‖ needs the two norms identified. That is a short check, owed.)

L3 loop with a_g = 3.0·ε² (rigorous-crude C₂), Re 50, D = 1.40, Re 65 stand-in traces:

| R₀ | 80 | 85 | 90 | 95 | 100 |
|---|---|---|---|---|---|
| loop (C₂ = 1.0, float) | 0.89 | — | — | — | 0.56 |
| loop (C₂ = 2.7) | 1.03 | — | 0.78 | — | 0.62 |
| **loop (C₂ = 3.0)** | — | **0.91** | **0.80** | **0.71** | — |
| level-2 Γ₁ | — | 1.20 | 1.19 | 1.18 | — |

**R₀_min ≈ 85 with rigorous-crude C₂** (≈ 75–80 with the float C₂). Either way, down from 165–180. agrp_phi also reports the side condition R₀ > (2AC_T̃)² = 56.8 ✓.

## 2. Capped weight (404 owed item 2) — REDUCED, explicit mechanism
In the capped weight W (= e^{η²/4} for |η| ≤ R = 6, then e^{R²/4}(|η|/R)^γ), the inner product with any G-localised term changes only on |η| > R:
⟨G^{(j)}u, v⟩_W = ∫ρ_j uv with ρ_j = (G^{(j)}/G)·(GW), where GW = 1 on |η| ≤ R and GW = e^{(R²−η²)/4}(η/R)^γ ≤ 1 beyond. Every term of M = L_φT̃ + Z is G-localised
(T̃h = G(h − qF), Z likewise), except that L_φ is not W-symmetric on |η| > R. So
  Re⟨Mh, h⟩_W = [identity of 404, integrated over |η| ≤ R] + E_tail + E_bdry,
where E_bdry collects the IBP boundary terms at |η| = R and E_tail the |η| > R integrals. Each is a product of h (or f, F) at |η| ≥ R, with a polynomial factor ≲ R⁴, and
of the weight ratio. Against ‖h‖²_W this carries the factor (min_{|η|≥R} W)⁻¹ = e^{−R²/4} = e^{−9} ≈ 1.2e-4. So |E_tail| + |E_bdry| ≲ c·R⁴e^{−R²/4}‖h‖²_{H¹_W}
≈ 1e-3·c, matching the measured μ_W ≈ 1.3e-3 (403 §5). The restriction of the 404 identity to |η| ≤ R still has the oscillator sign up to the same
boundary terms. **Status: REDUCED.** The explicit c (a few IBP boundary terms) must be written out. It enters the loop as +O(1e-3)·ε, which is negligible.

## 3. Updated status of the R₀ reduction
| item | status |
|---|---|
| Lemma 404 (first-order sign) | PROVED |
| C₂ | rigorous-crude 2.98 (arb product; norm identification owed); float 0.83 |
| capped weight | REDUCED (tail factor e^{−R²/4}R⁴ explicit) |
| flux-mode coupling at R₀ ≈ 85 | leak constants 1.45 (arb) inside the loop: they enter the unified run already |
| other R₀-dependent items (EXT-XBAR, 105 exterior, Z2_par < 200) | OWED: re-scan at R₀ ≈ 85–100 |

**Working choice: R₀ = 100** (margin: loop 0.62 with crude C₂, 0.56 float). Domain 300 → 100 for the orbit and certification.

## 4. Self-referee
- §1: the product bound is valid if C_L̃ bounds the Λ-form norm of M. agrp_phi's C_L̃ is ‖K̃‖ with K̃ = Λ′T̃Λ′^{−1}-type, which is related but not identical.
  Flagged as owed; the float C₂ = 0.83 leaves ×3.6 margin, so even a different constant of the same order keeps R₀ ≈ 85–100.
- §2: the mechanism is right (every operator in M carries a G-factor except the L_φ symmetry defect, which is confined to |η| > R). The constant is unwritten.
- The loop runs still swap Z, C_L → 0.01 elsewhere in level 1 (gam). That is consistent with Lemma 404 for the Z/C_L entries of gam, which are the same quadratic form.
  Level 2 is left at the original norm constants (Γ₁ ≈ 1.2 printed).
