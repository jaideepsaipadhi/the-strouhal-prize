# 199. Theorem-A constants at Re = 65: C_mv drift, LkJ + Biot–Savart loop, the 1.26 factor, the off-wake rate, η_b vs b0

Parameters: ν = 2/65, D = 1.3635, R₀ = 200, β = 13, A = D/√(4πν) = 2.19276, ε₀ = A R₀^{−½} = 0.155052.
Scripts (python-flint arb unless noted): scratchpad `a199_consts.py` (items 1, 3, 4, 5) and `agrp_r8b_re65_lkj.py`. The latter is a copy of
agrp_r8b_re65.py with g, a and (n0, n1, LkJ, m2) read from the env vars R8_G, R8_A and R8_C; it is mpmath, like r8b.
Run: `PPL_NU=0.03076923076923077 PPL_D=1.3635 python3 a199_consts.py` (~20 s); `R8_G=0.93065 R8_C="3.718 5.855 4.669 12.442" PPL_NU=… PPL_D=… python3 agrp_r8b_re65_lkj.py` (~10 s).

## 1. C_mv: drift term and a correction to doc 198's formula
Source: A_ROUND4, Round 11 (l.1373–1387), referee 11 (l.1407–1411) and Round 12 (l.1473).
- C_mv is a **mean-value (L²→L^∞) operator constant**: sup|u| ≤ C_mv · sup_window ‖u‖_{L²}. It is built from the unit-window Duhamel formula for ψu,
  where ψ is the cos² cutoff on 3 ≤ |η| ≤ 6.
- "1.71" is the **Duhamel kernel sum**: ‖G₁‖ + ∫₀¹ ‖G_s‖·|ψ″| + ∫₀¹ ‖G_s′‖·2|ψ′|, which is 0.447 + 0.326 + 0.936 = 1.70854.
  **It is not sup|f₀|.** Doc 198's C_mv = (sup f₀ + 0.94)e^{1.25} replaced 1.71 with sup f₀ (1.715 at Re = 50 is a numerical coincidence).
  That substitution is an error, and 198's value 10.0 is withdrawn.
- Drift 0.94 = ∫₀¹ ‖G_s‖ ds · sup|(η/2)ψ′| = (8π)^{−¼}·(4/3) · 3·(π/6) = 0.5955 × 1.5708 = 0.93540.
  - The OU drift (η/2)∂_η is written in similarity variables. It, ψ (R = 6, l = 3; r8c's final core is R = 6) and the conjugation factor e^{c+¼} = e^{1.25} (c = 1)
    are all **independent of ν, D and A**. So 0.94 is the same at Re = 65; nothing needs to be recomputed.
  - Sharper, and equally rigorous: take the true sup of (η/2)(π/6)|sin(π(η−3)/3)| on [3, 6] (arb subdivision) instead of 3·π/6. This gives 1.20375, so the drift term is 0.71683.

| | Duhamel | drift | C_mv = (Duhamel + drift)e^{1.25} |
|---|---|---|---|
| referee-11 crude (sup ≤ 3·π/6) | 1.70854 | 0.93540 | **9.2283** |
| sharp sup(η/2)\|ψ′\| | 1.70854 | 0.71683 | **8.4654** |
| doc 198 (withdrawn) | sup f₀ = 1.931 | 0.94 | 10.005 |

**Status: CLOSED (arb). C_mv = 8.466 (sharp) or 9.23 (crude) at every Re.** Doc 198's 10.0 was an overestimate from the conflation.
The constant stays crude by construction (heat–OU conjugation). The Mehler route would lower it further; this is not needed.

## 2. LkJ at Re = 65 and the Biot–Savart loop
- lipk0_consts.py (in /root/cyl/prod and in re65/; the two files are identical) hard-codes ν = 0.04 and the Round-7a inputs (g 0.9078, a 0.533). It is not ν-parametrised.
  The same formula is in agrp_r8c.py `b0A()` (l.244–248): LkJ = [(G_w² + 1/(1−a))/(1−a)]^{½}, with G_w = [(1−a)(1−e^{−(1−a)g})]^{−½} and a = a_g + d₂.
- The Re = 65 transferred config (lam0 0.98, R = 6: g = 0.93065, a_g + d₂ = 0.5643 + 0.00564 = 0.56994) gives, in arb:
  **G_w 2.65513, n0 3.71793, LkJ 4.66896, m2 12.4415**. This reproduces r8c's n0 3.718 and m2 12.442 exactly, which confirms the formula.
  Doc 198's scaled value 5.025 was an overestimate by a factor of 1.076.
- Note: 198 fed r8b with a = 0.5643. The value used in b0A is a_g + d₂ = 0.56994, and that is what is used here.

| run (a = 0.56994) | n0 | n1 | LkJ | m2 | m3 | inner u | inner v | ent u | ent v | loop (raw) | **loop, ent v ×1.25777** | inflation |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| consistent r8c set, g = 0.93065 | 3.718 | 5.855 | 4.669 | 12.442 | 32.02 | 0.1282 | 0.3676 | 0.0143 | 0.1552 | 0.6653 | **0.7053** | **3.39** |
| all constants at g = 0.9078 (conservative) | 3.8028 | 5.944 | 4.7048 | 12.5567 | 32.43 | 0.1300 | 0.3731 | 0.0145 | 0.1570 | 0.6746 | 0.7151 | 3.51 |
| 198 inputs (LkJ 5.025), for comparison | 3.718 | 5.855 | 5.025 | 12.442 | 34.48 | 0.1286 | 0.3888 | 0.0143 | 0.1616 | 0.6933 | 0.7373 | 3.80 |

C_BS = 0.27056. **Loop ≤ 0.705 (inflation 3.39). Worst case over the gap range 0.9078–0.93: ≤ 0.716 (3.51).**
Status: **CLOSED as a script rerun (mpmath, the r8b standard)**. The inputs come from r8c (arb).
The r8b kernel constants themselves are mpmath quadrature, not arb, which is unchanged from Re = 50.

## 3. The 1.26 global-L² factor
- Setting: ‖Dv_ent‖ over the unit window J_j = [τ₀+j, τ₀+j+1] is ≤ ε(τ₀+j)·K·sup_win(A-norm), with ε(τ) = A e^{−τ/2}.
  K and the window-sup of the A-norm do not depend on j.
- Global L²: Σ_j ‖·‖²_{J_j} ≤ K² sup_win² A² e^{−τ₀} Σ_j e^{−j} = (window-0 bound)² / (1 − e^{−1}).
  So the factor is (1 − e^{−1})^{−½} = **1.2577666** (arb).
- The ratio between consecutive windows is exactly e^{−1}, because ε² ∝ e^{−τ} and the window length is 1. A (and so D and ν) only scales ε₀, which is already inside the 0.1552.
  **The factor does not depend on A/ν.**
- Conditions: (i) the unit windows used in r8b's ‖·‖_J; (ii) the A-norm constants are window-sup (they are: n0, m2 and m3 are sup over windows).
  A different window length L would give (1 − e^{−L})^{−½}.
- Status: **CLOSED**. 1.26 was rounded up. The exact value, 1.25777, is used in §2.

## 4. Off-wake rate (Round-7 weight)
- The weight in the tail is w = e^{η_c²/4 + a(|η| − η_c)} with a = η_c/2 and η_c = 31.6, fixed in η (A_ROUND4 l.372). In physical terms, at x = R₀, it is e^{a|y|/√(νR₀)}.
  It is largest at x = R₀, since η = y/√(νx).
- Rate = a/√(νR₀) = 15.8/2.48069 = **6.369** at Re = 65. The Re = 50 value was 15.8/2.828 = 5.59, so the quoted "5.6" is ν-dependent.
  - If η_c is instead re-chosen at the δ = 0.1 limit, η_c = √(2δR₀/ν) = 36.06 and the rate is √(δ/2)/ν = 7.267.
  - With η_c = 31.6 kept, r7a's zone-1 commutator improves at Re = 65: q(η_c² + 8) with q = ν/(2R₀) gives 0.0774, against 0.1007 at Re = 50.
- Barrier side: k₁² ≲ M² e^{−2βd} with d ~ |y|, i.e. **e^{−26|y|}** against e^{6.37|y|} (or e^{7.27|y|}). It decays, with net rate ≥ 18.7.
  197 wrote e^{−13|y|}; that is the unsquared barrier. Its conclusion is unchanged.
- Status: **CLOSED (arb)**.

## 5. η_b judged against b0, and the skew-kill range
- Margin: m(η) = 0.04η² + 0.4 − 1 − 5.00027·η e^{−η²/4} − c. The constants check in arb: βA√ν = 5.00027, R₀^{−½} = 0.0707107.
- The coefficient c = 0.0707·(sup f₀ + sup φ₀ + C_τ) = 0.0707·(1.931 + 2.007 + 2.041) = **0.42272**.
  **It contains no C_mv.** C_mv enters only the boundary constant, so the correction in §1 does not change c. c stays 0.423, conditional on 198's §1 zero-trace inputs, and C_τ ≈ sup f₀ + 0.1 is still the 198 estimate.
- Objective: P(η) = e^{0.2η²}·C_mv·Mf(m), with Mf = ((1−e^{−2m})/(2m))^{½}/(1−e^{−m}). It is minimised on a 0.001 grid over [4.8, 7], in arb.

| η_b | m | Mf | e^{0.2η²}·Mf | × C_mv (8.465) |
|---|---|---|---|---|
| 5.40 | 0.1253 | 7.989 | 2724 | 2.31e4 |
| 5.48 (referee 198) | 0.1635 | 6.125 | 2485 | 2.10e4 |
| **5.583 (argmin)** | **0.2126** | **4.714** | **2403** | **2.034e4** |
| 5.60 | 0.2207 | 4.541 | 2405 | 2.04e4 |
| 6.0 | 0.4136 | 2.435 | 3262 | 2.76e4 |
| 6.5 (198 text) | 0.6664 | 1.528 | 7143 | 6.05e4 |

- **Chosen: η_b = 5.58.** This gives m = 0.2126, Mf = 4.714, and a b0 boundary factor e^{0.2η_b²}·C_mv·Mf = **2.03e4** with C_mv sharp, or 2.22e4 with C_mv crude.
  - The minimum is flat: it is 3% better than 5.48 (2.10e4). Both choices are acceptable; 5.58 is the optimum.
  - Referee 198's "2.5e3" is the product without C_mv. Including C_mv, it is 2.1e4.
- **Skew-kill range.** Take the exact d = x(√(1+νη²/x) − 1) at x = R₀. This is the worst case, since d increases in x at fixed η. Include log M² = 16.
  The exponent E(η) = −2βd + η_c²/4 + a(η−η_c) + 16 was enclosed on η ∈ [31.6, 2031.6]:
  **max E = −117.9** (at η_c), E(57) = −501, E(80.6) = −1113. The asymptotic slope is −(2β√(νR₀) − a) = −48.7 < 0, so E → −∞.
  - "|η| ≤ 57" therefore **holds, and the bound needs no upper end at all**. The kill is uniform in η ≥ η_c, and it covers both the d ≈ νη²/2 regime and the d ~ |y| regime.
  - The regime change (|y| = x at x = R₀) is at η = √(R₀/ν) = 80.6, not at 57 or 70.
  - The e^{−150} of 197/A_ROUND4 was the quadratic approximation. The exact value is e^{−118} after the M² prefactor e^{16}; it is still negligible.
- Status: **CLOSED (arb)** for the choice of η_b and the skew range. The b0 boundary factor 2.03e4 is CLOSED, given C_mv and c = 0.423.
  c inherits the IND/zero-trace status of 198 §1.

## Summary
| item | Re = 65 value | status |
|---|---|---|
| 1 C_mv | 8.465 sharp / 9.228 crude; ν-independent (198's 10.0 withdrawn: 1.71 is a kernel sum, not sup f₀) | CLOSED |
| 2 LkJ; BS loop | LkJ 4.669 (was assumed 5.025); loop 0.705, inflation 3.39 (conservative g: 0.716 / 3.51) | CLOSED (script rerun, r8b-standard mpmath) |
| 3 global-L² factor | (1−e^{−1})^{−½} = 1.25777, independent of A/ν | CLOSED |
| 4 off-wake rate | 6.369 (η_c 31.6 kept) or 7.267 (η_c re-chosen); against barrier e^{−26\|y\|} | CLOSED |
| 5 η_b | 5.58: m 0.213, Mf 4.71, b0 factor 2.03e4; c = 0.423 unchanged; skew kill uniform on η ≥ 31.6 (max exponent −118) | CLOSED, with c's inputs at 198 §1 status (zero-trace, IND) |
What remains outside this doc: the real trace inputs (S_f^tr, L_f^tr, T_W^tr), C_τ beyond the sup f₀ + 0.1 estimate, and r8b's kernel constants in arb (currently mpmath).

## Referee 199 (hostile; reruns 2026-09-30)
Reran `a199_consts.py` and `agrp_r8b_re65_lkj.py` (PPL_NU=2/65, PPL_D=1.3635, R8_G=0.93065, R8_C="3.718 5.855 4.669 12.442"). Every printed number reproduces to the digits in the doc. An independent float check of the LkJ formula gives G_w 2.65513, LkJ 4.66896, and a sup-grid of (η/2)(π/6)|sin(π(η−3)/3)| on [3,6] gives 1.20362.
| item | verdict | notes / corrected numbers |
|---|---|---|
| 1 C_mv | **ACCEPTED** | A_ROUND4 l.1386–1390 (Round 11) defines 1.71 = 0.447 + 0.326 + 0.936 as the heat Duhamel kernel sum. It uses the ψ bounds 0.548 and 0.524, and has no data sup in it. Referee 11 (l.1407–1411) adds the drift 0.935 and e^{1.25}. Round 12 (l.1473) then writes (1.71 + 0.94)e^{1.25} = 9.25. 198's substitution of sup f₀ is a conflation, as the doc says. The sharp drift 0.71683 is valid: ψ′ = −(π/6)sin(π(η−3)/3), and the sup is attained inside [3,6]. **C_mv = 8.4654 (sharp) / 9.2283 (crude), ν-independent: CLOSED (arb).** |
| 2 LkJ, loop | **ACCEPTED_WITH_NOTES** | LkJ 4.66896 and the loop 0.1282 + 0.3676 + 0.0143 + 0.1552·1.25777 = 0.7053 both reproduce. Note (i): the global-L² factor multiplies only ent v. If the same window-sum logic is also applied to ent u, the result is +0.004, i.e. 0.709. Report **loop ≤ 0.71 (0.72 at conservative g)**. Note (ii): the r8b kernel constants are mpmath, so the status is CLOSED (IND-level quadrature), not arb. |
| 3 factor 1.25777 | **ACCEPTED** | This holds only for unit windows and an e^{−τ/2} ε-profile, which both hold here. |
| 4 off-wake rate | **ACCEPTED** | 6.3692 / 7.2672 reproduce, and so does the barrier exponent 2β = 26. |
| 5 η_b, b0 factor, skew kill | **ACCEPTED_WITH_NOTES** | argmin 5.5830, m 0.21256, Mf 4.7135, product 2402.8, and b0 factors 2.0341e4 / 2.2174e4 all reproduce. The skew max is −117.94 and the slope −48.70. Note: c = 0.42272 uses C_τ = 2.041, the 198 heuristic. Doc 200 §5 replaces that with C_τ ≤ M0′‖(D_p+1)g‖ + trace + 0.02‖g‖, so c stays **conditional** on the D_τ data row and the traces. |
Final: items 1, 3 and 4 are CLOSED (arb). Item 2 is CLOSED at the r8b (mpmath) standard, with loop 0.709. Item 5 is CLOSED (arb) for η_b and the skew range, but b0 = 2.03e4 is **REDUCED**, because c and C_τ depend on certificate rows.
