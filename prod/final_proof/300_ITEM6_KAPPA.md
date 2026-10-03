# 300 — Item 6 / B5 / O3: the variable-κ term (b′), closed by removing the mean-value step

Inputs: 297 (§3 and Referee), 296 (B5), 294 (O3, budget), 255 §1.3, 248 §3–4, 199 §1, 265, 270, 282, A_ROUND4 Round 11 and Referee 11, re65/agrp_r8c.py (weight), scripts/a297/run297.log.
Script: `scripts/a300/agmon300.py` (python-flint arb, < 2 s) → `agmon300.log`. No other file edited; 02 not edited.

## 0. Verdict
**Item 6 is CLOSED (lemma PROVED; the comparison is arb on the 297 chain constants).**
- (b′) disappears. The boundary trace at |η| = η_b no longer goes through the unit-window heat-Duhamel mean-value lemma, which was the only place where κ ≠ 1 had to be handled separately. It goes through a fixed-τ weighted Agmon inequality instead. That inequality contains no ∂_τ, so it contains no κ.
- **Z1 contribution of (b′): 0.** Nothing is booked in Z1_Mr.
- **Δln B from (b′): ≤ 0.** The new trace constant is ≤ 0.0069·C_mv, so the B_TG already computed with C_mv remains a valid upper bound.
- **Z1 budget is unchanged:** 1 − √(0.6430·K_tr/(1−η)) = **0.19813** (K_tr 1, η 0), 0.15475 (η 0.1), 0.10348 (K_tr 1.25). The folded chain (threshold 0.6430) is the one used, not the unfolded 0.6407.

## 1. The four suggested routes
| route | verdict | reason |
|---|---|---|
| (i) time change s = ∫κ dτ | **fails** | κ = 1 + e^{−τ/2}f₀(τ, η) depends on η (255 §1.3). On the C_mv plateau, f₀ ranges from its maximum at η = 0 to Gaussian-small. Splitting κ into κ̄(τ) plus a remainder leaves an O(F₀) remainder that still carries ∂_τ |
| (ii) time weight | **fails** | ε(τ) is largest at τ₀, and 270 §3 shows the worst window is the first one, where any weight e^{θs} equals 1. 297 Referee: a window-only sup is not an operator norm |
| (iii) IBP in τ | **not needed / lossy** | Dividing by κ turns (1−κ)∂_τu into (κ⁻¹−1)Lu. After one η-IBP this needs sup_τ‖u′‖ against ‖G_s′‖ ~ s^{−3/4}. That works, but a rough estimate (not computed in arb) puts its cost at about +0.12 in ln B. Route (v) uses the same input (sup_τ‖φ′‖_w) with no Duhamel at all |
| (iv) maximal regularity, better C_∂τ | **not needed** | C_∂τ is not used in any capacity |
| **(v) weighted Agmon at fixed τ** | **CLOSES** | §2 |

## 2. Lemma 300 (trace at |η| = η_b without time regularity). Status: **PROVED**
**Setting.**
- φ = k₁ is the unknown of the group-A chain (282: odd, flux-free).
- w = e^{2m} is the r8c weight: m = η²/8 for |η| ≤ R = 7, and m′ = r(η) = η/4 − √(η²/16 − c) > 0 beyond R. So **w is nondecreasing in |η|**.
- The A-norm rows give n₀ := sup_τ‖φ(τ)‖_w and n₁ := sup_τ‖φ′(τ)‖_w per unit A-data (A_ROUND4 l.1512; agrp_r8c `b0A`; 270 cell enclosures, which include the t > 60 tail).

**Statement.** For every τ ≥ τ₀ and every 0 < η_b ≤ R,
  |φ(τ, ±η_b)| ≤ e^{−η_b²/8}·(‖φ(τ)‖_w‖φ′(τ)‖_w)^{½} ≤ e^{−η_b²/8}√(n₀n₁)·D.

**Proof.**
1. φ(τ) ∈ H¹_w ⊂ H¹, so φ(τ, η) → 0 as η → ∞. Hence φ(η_b)² = −2∫_{η_b}^∞ φφ′.
2. Since w is nondecreasing, w ≥ w(η_b) = e^{η_b²/4} on [η_b, ∞). Cauchy–Schwarz then gives φ(η_b)² ≤ 2e^{−η_b²/4}‖φ‖_{w,(η_b,∞)}‖φ′‖_{w,(η_b,∞)}.
3. φ is odd, so each half-line norm is ≤ 2^{−½} times the full norm. The product therefore gains a factor ½.
4. The point −η_b is handled by symmetry. ∎

**Consequence for T_G (248 Lemma T_G′, 237 step 4).** The boundary datum on |η| = η_b enters only through K₀ = max(m₀-trace, e^{0.2η_b²}·[trace bound]).
- The old trace bound was C_mv·sup_win‖φ‖_{L²} ≤ C_mv·n₀D.
- The new trace bound is C_ag·n₀D, with **C_ag := e^{−η_b²/8}√(n₁/n₀)**.
- K₀ can only decrease, and M = E(K₀ + J) is monotone in K₀. So every B_TG / B_tail value computed with C_mv (or with C_mv′) is still a valid upper bound. **No variable-κ mean-value lemma is needed.**
- The m₀-trace on x = R₀ does not involve κ, since φ(τ₀) = 0 and its source is Gaussian (221).

Why κ is no longer an issue: the full variable-κ equation, κ∂_τφ = Lφ + …, has already been used once, in the folded energy chain that produces n₀ and n₁ (265 R1 ACCEPTED; κ ∈ [1 − e₀F₀, 1 + e₀F₀] in the energy and κ⁻¹ in Δa). The trace step now consumes only those sup-in-τ outputs, so κ never has to be handled a second time.

## 3. Numbers (arb, `agmon300.py`; n₀ 4.2923 and n₁ 6.5687 from run297 variant AT, folded, R₀ 300, D 1.47)
| η_b | C_mv | C_mv′ (κ_d 0.1017) | withdrawn frozen-κ C_mv′·(1+ε_f)/(1−ε_f), ε_f 0.2004 | **C_ag** | C_ag/C_mv | Δln B vs C_mv′ |
|---|---|---|---|---|---|---|
| 4.85 | 9.45756 | 9.56709 | 14.36261 | **0.065378** | 0.006913 | **−4.986** |
| 4.855 | 9.46025 | 9.56979 | 14.36665 | 0.064983 | 0.006869 | −4.992 |
| 4.9 | 9.48448 | 9.59403 | 14.40304 | 0.061513 | 0.006486 | −5.050 |
| 4.92 | 9.49525 | 9.60481 | 14.41922 | 0.060021 | 0.006321 | −5.075 |
| 5.58 | 9.85097 | 9.96071 | 14.95353 | 0.025241 | 0.002562 | −5.978 |

- **Robustness.** C_ag ≤ C_mv(4.85) holds whenever n₁/n₀ ≤ **3.2e4**. Any later correction to n₀ or n₁ cannot reverse the inequality: the 265 R1 Q′ tail (~2 %), the 282 G′-component flag on c_d, or the change from float to arb enclosures.
- Only the claim "Δln B ≤ 0" is used. The Δ ≈ −5 is a **bonus that is not banked**: B_TG's product form e^{0.2η_b²}C·Mf·e^G was written assuming the K₀ term dominates, so lowering C needs B re-derived as e^G(K₀ + J). That is optional.
- Side effect: 255's O2 (C_mv′, Δln B +0.011, needing the κ_d row only for the trace) also leaves the trace step. κ_d is still needed in T_G's rate, so it is not removed from the ledger.

## 4. Z1 budget status
| term | before (297) | now |
|---|---|---|
| Z1_(b′) | 0.3121 (unfold, C_∂τ = m₂ 11.17), OPEN | **0** (PROVED; no unfold, folded chain kept) |
| threshold (1−Z1)²(1−η) ≥ c·K_tr | 0.6407 (unfold) | **0.6430** (folded, 297 item 4) |
| Z1_max = 1 − √(0.6430 K_tr/(1−η)) | 0.1996 | **0.19813** (K_tr 1, η 0); 0.15475 (η 0.1); 0.15899 (K_tr 1.1); 0.10348 (K_tr 1.25) |
| ln B | +0.39 would not fit (296) | **unchanged, < 64.0754** (still conditional on B4) |

All of the Z1 budget remains for the other blocks (294: O4, O5–O7, O16–O18, Z₁^c). None of those changes here.

## 5. Status
| item | status |
|---|---|
| 6 / B5 / O3 (b′) | **CLOSED.** Lemma 300 PROVED. The comparison C_ag ≤ 0.0069·C_mv is arb on chain constants of the 270/297 class (float with monotone enclosures) |
| side flag | C_g (248 §4.2, backward Oseen cell) is a separate interior-gradient step in physical variables. Its U−1 transport correction was already REDUCED item (i) there. Not affected |

Ledger edits suggested (not made): 296 B5 → CLOSED by 300; 294 O3 → CLOSED; 255 §1.3 row (b′) → superseded by Lemma 300.

## Referee
(pending)

## Referee
**Verdict: ACCEPTED_WITH_NOTES. The lemma is PROVED, but the numbers are CONDITIONAL on 299/301.**
- **Lemma 300 is correct as an inequality.**
  - **Weight:** w = e^{2m} with m′ = η/4 > 0 on (0, R], and m′ = η/4 − √(η²/16 − c) > 0 beyond R (c > 0). So w is nondecreasing on [η_b, ∞). Since η_b ≤ R, w(η_b) = e^{η_b²/4}.
  - **Decay:** φ → 0 at ∞ follows from H¹_w ⊂ H¹(ℝ), because w ≥ 1. No extra hypothesis is needed.
  - **Oddness:** used correctly. The half-line norms are ≤ 2^{−½} of the full norms, which gives exactly ½·2 = 1. Without oddness the bound only loses √2.
  - **Rerun:** agmon300.py was rerun and reproduces C_ag(4.85) = 0.065378, C_ag/C_mv = 0.006913 and the 3.2e4 robustness margin.
- **Note 1: conditional on 299's finding.** n₀ and n₁ are r8c `b0A` outputs. They are n0 = Gw/(√g·q_e) and n1 = √((Gw/(1−e₀C_T))² + n0²), evaluated in run297 variant AT. These come from the level-2 energy chain dQ ≤ −2(1−a)X² + 2XS, which 299 shows is FALSE in the r8c tail. **The numbers are therefore conditional on 301's repair.**
  - **Mitigation:** ‖φ′‖_w = ‖v′ − m′v‖ with m′ bounded (≤ 7/4), so n₁ is a Q-type quantity. That is the part 299 says survives in (Q̂, Y), not an X-readout.
  - **Margin:** n₁/n₀ may grow ×4800 before C_ag > C_mv.
  - **Conclusion:** Item 6 is CLOSED structurally. Its use (Δln B ≤ 0) requires that the repaired chain still supplies finite sup_τ‖φ‖_w and sup_τ‖φ′‖_w.
- **Note 2: was C_mv only the trace?** Yes. In 237/248 T_G, C_mv enters only through K₀ = max(m₀-trace, e^{0.2η_b²}C_mv·m_core), so replacing it is legitimate. **However, §1 (iv)'s claim that "C_∂τ is not used in any capacity" is too strong.** 255 row (a), Z1_Mr = e₀[(F₀ʳ + F₁ʳ)Γ + B₀ʳΓ_g + F₀ʳ·C_∂τ], still carries a ∂_τ term for the core-diagonal M[f₀] coupling. 296 conflated this term with (b′).
  - **Owed:** state explicitly whether the F₀ʳC_∂τ term in Z1_Mr is (i) a separate, still-OPEN entry, or (ii) the (b′) booking only, in which case it is removed.
  - **Until then:** "Z1 budget unchanged / all of 0.198 free" is PLAUSIBLE, not PROVED.
- **Note 3: the trace lemma needs the trace of the right field.** 255 (c) glues k_t = k_c at |η| = η_b. Confirm that the field whose trace is taken is the odd k₁ of 282, not the flux-carrying k. Parity only affects the factor √2.
- **Ledger:** 296 B5 / 294 O3 / 255 (b′) → CLOSED (conditional on the 299/301 repair). The ledger edits are not made by the referee.
