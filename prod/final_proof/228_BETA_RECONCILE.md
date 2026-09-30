# 228 — β reconciliation for the Re = 65 tail lemma (Lemma T)

Parameters: ν = 2/65, D = 1.3635, A = D/√(4πν) = 2.19276, R₀ = 200, η_c = 31.6, a = 15.8, C_mv = 8.465. Script: scratchpad `b228/beta228.py`, `ex2.py` (mpmath 30 dps, 0.005 grids; seconds).

## 1. Which β is used where

| object | source | β | ν | Gaussian rate βν/2 | status |
|---|---|---|---|---|---|
| Lemma T (k1 tail, domain {x ≥ R₀, \|η\| ≥ η_b}) — Re 50 statement | A_ROUND4 l.1866, R19 4a (l.2193), Ref.19 patch | 10 | 0.04 | 0.2 | legacy |
| **Same lemma, Re 65 statement** | 197 §3 | **13** | 2/65 | **0.2** | chain value |
| margin, Mf, η_b, B | 198, 199 §5, 205, 212 §1.4 | 13 (0.04η²+0.4, e^{0.2η²}, βA√ν = 5.00027) | 2/65 | 0.2 | consistent |
| off-wake rate / skew kill | 199 §4–5 | 13 (2β = 26, slope 48.7) | 2/65 | — | consistent |
| φ′ cell factor e^{βρ} | A_ROUND4 l.2202 → 212, 221 | **10 (wrong at Re 65)** | 0.04 | — | fix below |
| Lemma BX statement | 221 §2 | quoted "β = 10" | — | uses 0.2η², −133.9 (β = 13 numbers) | mislabel |
| upstream Lemma V (x < R₀) | A_ROUND4 l.2392 | 10 (separate lemma) | — | — | separate, admissible |

- "Lemma T off-wake" and "the k1 tail lemma in the wake" are **one lemma** (single barrier e^{−β(r−x₁)}; wake and off-wake are its two regimes). 197 §3 is its Re 65 restatement with β = 13. There is no second β inside group A's tail.
- Lemma V (upstream barrier e^{−β(r−x)}, rotated anchor) is a different lemma; it may keep β_V = 10 (admissible, 10 < 16.25; factor 1/(πβ_V) = 0.032) or take 13 (0.0245). Either is fine; **keep β_V = 10 as written** and record it as a separate constant.
- **Diagnosis of the 221 flag:** 221 copied the A_ROUND4 header "β = 10" but every number it used (0.2η², 0.056·B·N, −133.9) is the β = 13 value. The referee's 0.154η² / 0.50·B·N is β = 10 evaluated at ν = 2/65, which is not the chain's β. **Flag WITHDRAWN** on the rate; the label in 221 is wrong, its numbers are right (up to §3 corrections).

## 2. Admissibility of β = 13 (every use)

| constraint | requirement | value at β = 13 | status |
|---|---|---|---|
| barrier identity (∂₁ − ν∆)e^{−βd} = e^{−βd}(β/r)[d(1−2νβ)+ν] > 0 | β < 1/(2ν) = 16.25 | 1 − 2νβ = 0.2 | CLOSED |
| off-wake: k1² ≲ e^{−2β d}, d ~ \|y\|, vs weight e^{a\|y\|/√(νR₀)} | 2β > 6.369 (7.267) | net 19.63 (18.73) | CLOSED (arb) |
| skew kill uniform in η ≥ η_c | 2β√(νR₀) > a | slope −48.70 | CLOSED (arb) |
| source hypothesis \|S\| ≤ s e^{−βd} | wake Gaussians e^{−η²/4}: 0.25η² ≥ βd_exact (≤ 0.2η²); off-wake ω₀ Oseen rate 1/(2ν) = 16.25 > 13 | margin 0.05η² / rate 3.25 | CLOSED structurally (off-wake ω₀ rate IND, not re-derived here) |
| interface x = R₀ | data m₀ (trace); no β constraint | — | n/a |
| boundary \|η\| = η_b | M ≥ e^{βd(η_b)}·C_mv·(core) ; sup_x βd(η_b) = 0.2η_b² (quadratic is the x→∞ sup) | e^{0.2η_b²} is an upper bound | CLOSED |
| alternative β = 10 at Re 65 | margin better (m ≈ 0.38) but skew kill: Emax = −46.6, fails at δ_p ≥ 33.4 (exponent +1.0); (T-a) 0.50·B·N | — | REJECTED |

**Chosen: single β = 13 for Lemma T at Re 65** (plus β_V = 10 for Lemma V, separate).

## 3. Re-audit of β-dependent exponents

### 3.1 Barrier margin — NEW correction (geometry)
198/199/205/212 use the quadratic wake form base = βν[(1−2νβ)η²/2 + 1] (d ≈ νη²/2, x ≈ r). The exact per-unit-τ margin is
(x/r)·β[d(1−2νβ) + ν], d = x(√(1+νη²/x) − 1), smallest at x = R₀ (both x/r and d increase in x). The quadratic form **overstates** m:
at δ_p 2.51, η_b 6.25: m 0.2016 → 0.1934; at δ_p 33.4 (η_b 12.02): 0.1975 → 0.0987; at δ_p 64.1 (η_b 15.79): → −0.087 (lemma fails at that η_b).
Re-optimised with the exact margin at x = R₀ and boundary factor e^{0.2η_b²}:

| δ_p | η_b* (212 → 228) | m | Mf | B (212 → 228) | ln B |
|---|---|---|---|---|---|
| 1.78 | 6.055 → 6.065 | 0.2015 | 4.971 | 6.36e4 → 6.59e4 | 11.10 |
| **2.51** | 6.250 → **6.260** | **0.1984** | **5.049** | 1.04e5 → **1.08e5** | **11.59** |
| 3.82 | 6.595 → 6.610 | 0.1990 | 5.034 | 2.53e5 → 2.66e5 | 12.49 |
| 10.3 | 8.095 → 8.125 | 0.1959 | 5.114 | 2.10e7 → 2.35e7 | 16.97 |
| 25.7 | 10.87 → 10.94 | 0.1930 | 5.188 | 7.74e11 → 1.09e12 | 27.72 |
| 33.4 | 12.02 → 12.115 | 0.1920 | 5.217 | 1.49e14 → 2.48e14 | 33.14 |
| 64.1 | 15.79 → 16.015 | 0.1888 | 5.304 | 1.88e23 → 8.51e23 | 55.10 |

199 §5 (δ_p-free, c = 0.4227, η_b ≈ 5.58): x/r = 0.9976, correction ≈ −0.005 in m; 199's 2.03e4 moves by ≲ 3% (not re-tabulated). The deficit-transport term 5.00027·η e^{−η²/4} is still the quadratic-form evaluation (negligible at η_b ≥ 6: ≤ 3e-3) — IND.
Status: **CLOSED (mpmath, grid; not interval arb)** — B up to ×1.7 at δ_p 33.4, ×4.5 at the outlier.

### 3.2 Skew kill (199 §5, 212, 221 Lemma BX)
- E(η) = −2βd_exact(R₀, η) + η_c²/4 + a(η − η_c) on [31.6, 2031.6]: **max E = −135.52 at η_c** (recomputed; direct check −26·14.815 + 249.64). 199 quoted −133.9 (after removing its +16); **not reproduced** — the recomputed value is 1.6 more negative, so −133.9 is conservative. Keep −133.9.
- **φ′ cell factor was e^{10} (β = 10 legacy); at β = 13 it is e^{βρ} = e^{13}** (ρ = 1). If the barrier ratio across a cell is bounded honestly by |∇d| ≤ √2 on x ≥ R₀: e^{13√2} = e^{18.4}.
- Threshold (221 (H4)): 2 ln B − 133.9 + 13 < 0 ⇔ **ln B < 60.45** (was 61.95); with e^{18.4}: **ln B < 57.76**; ρ = 0.1: ln B < 66.3.
- Rows (exponent with e^{13} / e^{18.4}, using §3.1 B): δ_p 2.51: −99.3 / −93.9; δ_p 33.4: −56.2 / −50.8 (221 said e^{−58.7}; now **e^{−56.2}**); outlier 64.1: −12.3 / −6.9 — still passes.
- Lemma BX's δ_skew ≤ P·B²·e^{−133.9+13} = P·e^{−120.9+2lnB}: relative effect on Γ₁, loop, b0_A ≤ e^{−54} for δ_p ≤ 33.4.
Status: **CLOSED (mpmath)**, verdict unchanged; constants in 221 (H4) and §2.3 step 1 to be read as ln B < 60.45 (57.76 conservative), −120.9.

### 3.3 (T-a) estimate (221 §2.4)
‖h·1_{|η|>η_b}‖_H ≤ B·N·(√(π/(0.4−0.25))·erfc(√0.15·η_b))^{½} = **0.0532·B·N** at η_b 6.25 (221: 0.056, rounding; 0.0533 at 6.26). The referee's 0.50·B·N is the β = 10 value (0.4991) — not applicable. With B = 1.08e5: 5.8e3·N. Conclusion "(T-a) must not use Lemma T" and the vacuity argument are unchanged.
Status: **CLOSED**; referee correction (i) withdrawn.

### 3.4 Off-wake (199 §4)
2β = 26 vs 6.369 / 7.267 ⇒ net 19.63 / 18.73 (199 wrote 18.7 for the 7.27 case). CLOSED.

## 4. Summary

| item | value | status |
|---|---|---|
| β for Lemma T at Re 65 | **13** throughout (197/198/199/205/212/221 numbers); 221's "β = 10" is a label copied from Re 50 A_ROUND4 | CLOSED (reconciled) |
| Lemma V (upstream) | β_V = 10, separate lemma, admissible | CLOSED (structural) |
| referee-221 0.154η² / 0.50·B·N | β = 10 at ν = 2/65; not the chain's β | WITHDRAWN |
| barrier margin geometry | quadratic form overstates m; exact at x = R₀; B(δ_p 2.51) = 1.08e5, B(33.4) = 2.48e14, outlier 8.5e23 | CLOSED (mpmath) — NEW correction |
| φ′ cell factor | e^{13} (not e^{10}); conservative e^{18.4} | CLOSED — NEW correction |
| skew-kill threshold | ln B < 60.45 (57.76 conservative); worst row outlier ln B 55.10 passes | CLOSED (mpmath) |
| Lemma BX | δ_skew ≤ P·e^{−120.9+2lnB} ≤ e^{−54}P for δ_p ≤ 33.4 | verdict unchanged (still conditional on (H6), δ_p) |
| (T-a) | 0.0532·B·N | CLOSED |
| off-wake net rate | 19.63 / 18.73 | CLOSED |

**No verdict changes.** Two real corrections: (a) exact-geometry margin (B ×1.04–4.5; ln B shifts ≤ +1.5); (b) cell factor e^{13}. Residual gaps: grids are mpmath not arb intervals; the 199 −133.9 value was not reproduced (recomputed −135.5, conservative direction); the off-wake ω₀ source rate (16.25 > 13) and transport term are IND. 02_LEAF_LEDGER.md not edited.

## Referee 227/228 (hostile; 228 part)
Reruns: beta228.py and ex2.py reproduce §3.1 table (both 212-form and exact columns), Emax −135.520 (independent mpmath: −26·d(R₀,31.6) + 31.6²/4 = −135.5198), slope −48.698, off-wake 19.631, (T-a) 0.053213 (β=13) vs 0.49907 (β=10), β=10 skew +1.0 at δ_p 33.4. Barrier at η_b 6.25: exact 1.95430 vs quadratic 1.9625 (independent).
| item | verdict |
|---|---|
| one Lemma T, β = 13; 221 label copied | ACCEPTED (grep-level; consistent with numbers used in 198/199/212/221). Lemma V β_V = 10 separate: ACCEPTED. |
| exact margin (x/r)β[d(1−2νβ)+ν], min at x = R₀ | CONFIRMED: at fixed η, d = x(√(1+νη²/x)−1) and x/r = (1+νη²/x)^{−1/2} both increase in x. Note: m's definition (what is subtracted from the base) is not restated in 228; the table is only reproducible from the script. |
| B values, ln B | CONFIRMED (2.51: 1.08e5/11.59; 33.4: 2.48e14/33.14; 64.1: 8.51e23/55.10). |
| threshold ln B < 60.45 | arithmetic CONFIRMED ((133.9−13)/2); 57.76 with e^{13√2}. Uses 199's −133.9 (not reproduced; −135.5 recomputed, conservative) — fine. |
| cell factor e^{13} | ACCEPTED_WITH_NOTES: e^{βρ} needs \|∇d\| ≤ 1 across the cell; d = r − x has \|∇d\| ≤ √2, so the honest bound is e^{18.4} ⇒ use **ln B < 57.76** as the stated threshold, not 60.45. Outlier (55.10) still passes, margin 2.7. |
| Lemma BX δ_skew ≤ P e^{−120.9+2lnB} | CONFIRMED with e^{13}; with √2 cell: e^{−115.5+2lnB} (≤ e^{−49}P at δ_p 33.4). Verdict unchanged, conditional on δ_p ≲ 64 (unbounded at present) and mpmath grids (not arb). |
Verdict 228: ACCEPTED_WITH_NOTES; adopt the √2 cell factor as primary.
