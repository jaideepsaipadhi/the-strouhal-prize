# 173 — Item 9 recheck: Thm 119-U at the R₂ = 100 layout with the Dirichlet-edge Π_S (v29)

Script: scripts/hk_split.py → hk_split.log (float, < 5 s). It uses 119/138's proxy sups (C̄ = 1.2, Ḡ = 12, U₁ = 1.05) and hk_bound's ρ₀/ρ₁. Layout: ρ_b = 34.7, S₁ = [37, 50], R₂ = 100, so ℓ = ln(50/37) = 0.301, gap = ln(37/34.7) = 0.064, and (1.5/ℓ)P_ℓ = 4.98.

## 1. The question asked: does the Dirichlet-edge Π_S break 119-U at k = 120–200? — NO
| k | 120 | 150 | 200 | 400 | 10³ | 10⁴ |
|---|---|---|---|---|---|---|
| a_k, DtN Π_S (withdrawn) | 48.02 | 30.96 | 23.03 | 16.15 | 13.03 | 10.68 |
| **a_k, Dirichlet Π_S (172)** | **48.88** | 31.49 | 23.41 | 16.39 | 13.20 | 10.77 |
| Π_S (Dirichlet) | 0.224 | 0.136 | 0.098 | 0.062 | 0.043 | 0.024 |

The edge split changes a_k by ≤ 1.8 %. Item 9 is **CLOSED (IND: proxy sups)**: the split is harmless for 119-U, and item 11 (DtN-edge c_A) is **not needed**, so it stays optional.

## 2. What the recheck exposed: at this layout 119-U gives y ≈ 10–49, not 1.03 — NEW GAP
- 138 §3 computed σ₃ and the route-R3 loss with y ∈ {0.736, 1.03}. Here y := sup_k a_k is the core→ring commutator bound of 116/127, and 1.03 is the **116-F floor**, a lower bound on y ("y cannot be below the floor").
- The only available upper bound for |k| ≥ 120 is 119-U, which is IND here because it uses proxy sups. At this layout it is dominated by the sup|rχ₁′| = 1.5/ℓ factor on the thin ring:
  - ψ piece → (1.5/ℓ)·|k|Ωρ₀ → 4.98;
  - potential/pressure piece → (1.5/ℓ)e^{−gap} = 4.67;
  - so a_∞ ≈ 9.65, and a_k = 48.9 at k = 120.
- (At 119's ℓ = π layout the same terms are 0.48 + 0.11. The R₂ = 100 layout shrank ℓ ×10.)
- 138 did not flag that y must also cover |k| ≥ 120.

Route-R3 Z₂ loss (138's `best`, ρ_R′ = 0.073, d = 0; reproduces 138's 0.416 at y = 1.03):

| y | 1.03 (138) | 9.65 (k → ∞) | 10.8 (k = 10⁴) | 23.4 (k = 200) | 48.9 (k = 120) |
|---|---|---|---|---|---|
| R3 loss | 0.416 | 0.029 | 0.024 | 0.0062 | **0.0015** |

Conditional statement: with a single k-uniform y (116's sup_k convention, forced while x̄ couples the harmonics so that θ cannot be chosen per k), and with ρ_R′ = 0.073 and d = 0 carried from k = 2 to k ≥ 120 without a run, the high-k harmonics cost ×14 (k → ∞) to ×280 (k = 120) in Z₂ against 138's assumption. With a per-k θ the binding case is k = 120 alone.
- This is IND: the sups are proxies. The mechanism, however, is structural: the 1/ℓ scaling of a sup-type commutator bound on a thin log-ring.

## 3. Routes (OPEN, new ledger item)
(a) **Sharpen 119-U by ring decay**, as 127-P did for the pressure: a mode-wise L² ring bound for q_f∇χ₁ (the potential m-modes decay like (ρ_b/r)^{m+1} across the gap; this is what gives the 116-F floor 1.03). This fixes the pressure half (4.67) only. The ψ-piece (1.5/ℓ)|k|Ωρ₀ → 4.98 needs its own sharper bound on λψ∇^⊥χ₁, which is untouched by ring decay. Any claim that a_∞ approaches 1.03 is a conjecture.
(b) **Layout.** A wider S₁ in log r lowers 1.5/ℓ: [37, 90] gives ℓ = 0.89 and (1.5/ℓ) = 1.69, so a_∞ ≈ 3.3. It is constrained by ρ_c < R₂ = 100 and by the parametrix overlap (126/138).
(c) **Treat 120 ≤ k < k₁ inside the core** (raise the tail threshold). The cost grows with K.

## Status
| item | status |
|---|---|
| 9: Π_S split vs 119-U at k = 120–200 | **CLOSED**: ≤ 1.8 % change; item 11 not needed |
| NEW: y at the R₂ = 100 layout for \|k\| ≥ 120 | **OPEN, significant (IND)**: 119-U gives y = 9.7–48.9 (R3 loss 0.029–0.0015, conditional on sup-y and the ρ_R′ carry-over) vs 138's 1.03 (0.42). Routes (a) for the pressure half plus a ψ-piece bound, (b) layout, or (c) a larger core |

## Referee (2026-09-29)
(1) and (2) ACCEPT.
(3) AMEND: the gap is real (y is sup_k per 116; 138 missed |k| ≥ 120), with three corrections: the bound is IND not proved; the sup-y convention is stated; the ρ_R′ carry-over is flagged.
(4) AMEND: the script now uses 138's best() and the log is regenerated (0.4157 reproduced).
(5) AMEND: the ψ-piece is not fixed by ring decay. All applied.
(Note: c_A 5.693 is the D₂-Dirichlet value, correct for the Dirichlet-edged k; the referee's Ω_e remark does not apply.)
