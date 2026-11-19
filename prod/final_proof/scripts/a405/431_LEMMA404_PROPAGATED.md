# 431 — Lemma 404 propagated consistently through level 1 and level 2: loop 0.493 at R₀ = 100 (0.685 at 85)

Status 2026-11-19. RUN (a403/agrp_unified_404.py = agrp_unified_numrange.py + overrides ZOV/CLOV/TOV/COV; arb level 1, padded-float level 2). Re 50, D 1.40, ν 0.04.

Before: the R₀ scans (403–406) used NUMRANGE=1, i.e. Z, C_L → 0.01 placeholders in level 1 (gam), with unprojected T, C — not a derived configuration.
Now every entry comes from a stated bound:
| slot | old | now | source |
|---|---|---|---|
| level-1 Z (first-order dissipation defect) | 0.01 (placeholder) | **ε₀·C₂ = 0.197·2.373 = 0.4675** | Lemma 404 kills the first order; the second-order loss ε²C₂ is charged as Z_eff = εC₂ ≤ ε₀C₂ (430) |
| level-1 C_L | 0.01 | **0** | same identity (C_L entered only through the first-order form) |
| level-1 T, C | 1.675, 2.498 (unprojected) | **1.1461, 1.2649** (P_Q-projected arb, 430) | Q-class convention (flux mode via the border, lk unchanged) |
| level-2 a_g | AG2·ε² | **2.373·ε²** | 430 |

| configuration (R₀ = 100) | Γ | Γ_g | b0_A | **L3 loop** |
|---|---|---|---|---|
| old placeholders (NUMRANGE) | 2.233 | 6.139 | 10.85 | 0.605 |
| **consistent, projected T, C** | 1.647 | 4.282 | 9.58 | **0.493** |
| consistent, unprojected T, C (conservative) | 2.368 | 6.818 | 10.86 | 0.622 |
R₀ = 85, consistent projected: **0.685**.

**Status:** Lemma 404's improvement is now carried through both levels with rigorous constants (arb norms + the proved identity). The R₀ = 100 group-A loop closes with
margin 0.38–0.51 (projected / conservative). Remaining fine print: the leak/flux-border constant lk still uses the unprojected chain (correctly so — the flux mode lives
there); the capped weight's O(1e-3) term (405 §2) is not yet added (negligible at this margin).
