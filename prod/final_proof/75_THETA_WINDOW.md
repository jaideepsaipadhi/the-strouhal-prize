# 75 — The θ_T window under 62's Schur-coercivity gluing (54 §6 recomputed)

2026-09-28. Answers REFEREE_LOG "referee of 44, 50, 52, 54, 62", item 54-E4: 54 §6's ‖A‖ blocks and θ_T window were written for 47's parametrix gluing and are SUPERSEDED. Here they are redone in 62 §4's exact block inverse. **02_LEAF_LEDGER.md was not edited; no other proof file was edited.**

Script: `scripts/b12_theta_window.py` → `scripts/b12_theta_window.log` (float, < 2 s; the tail of the log holds the sensitivity reruns). All numbers are FLOAT and INDICATIVE; every OPEN input is a 64 plug-in (`z0z2_inputs.json` `ind` values) unless stated. Consistent GP-E bookkeeping as in the 63–65 referee: A_SS0 = max(A_core, A_ext = 3.88e3, E_nw) = 3.88e3, no sup-route wall blocks, L_S = L₀ + L₁/σ* = 506, c_E = 1 (58), Λ_P = 6.025 (54's global min), K_T = 287.

**Dependence on doc 72 (−Δ vs −PΔ pairing, in progress).** Everything below is written with g := 1/γ_Σ and with κ_ct, λ_tc, β measured in the Y_T norm of *whatever single pairing 72 fixes*. The numbers use 54's −PΔ value ‖T‖ = 69.8 and the (b)-form loss 15%, so g = 82.1. (i) If 72 keeps −PΔ, lemma (a) of 62 is not available (referee G2) and γ_Σ must come from the computed form (b) with P = L_tc C L_ct built in the −PΔ pairing; g then is exactly what this doc assumes. (ii) If 72 returns to −Δ, ‖L_tt⁻¹‖ = 46.4 but the wall pressure term of 54 S2 comes back. **Sensitivity:** g = 46.4 vs 82.1 moves the optimal target by < 5% (log tail, "Tnorm=46.4" and "loss=0.0" rows), because the binding terms are g-free. So 75's conclusions are **robust to 72's outcome; only the constants in the T-row products need re-substitution**. What does depend on 72 is whether γ_Σ > 0 is certifiable at all (62 G2, BLOCKING for (a)).

## 0. Status table

| # | item | result | label |
|---|---|---|---|
| 1 | ‖A‖ blocks, Schur form (§1) | a_SS = ‖C‖ + κ_ct g λ_tc; **a_ST = κ_ct g** (θ-free); **a_TS = θ_T g λ_tc**; **a_TT = θ_T g** | PROVED given ‖Σ⁻¹‖ ≤ g (Lemma M of 63 + 62 §4.1) |
| 2 | Z₀ of the D-block with inexact core (§2) | **I − A L = [[R + C L_ct Σ⁻¹L_tc R, 0], [−Σ⁻¹L_tc R, 0]]**, R = I − C L_cc. The c←t and t←t entries are **exactly 0**. Row c: ε(1 + κ_ct g β); row t: θ_T g β ε | PROVED (algebra) |
| 3 | 54 §6 / 47 / 64 lower edge θ_T > κ_ct | **Gone.** κ_ct no longer bounds θ_T from below | PROVED |
| 4 | New necessary condition on the core defect | ε(1 + κ_ct g β) < 1 − z_cg − z_ce ⇒ **ε ≲ 5e-3** at plug-ins. 48's ‖E^p‖ ≈ 0.1 (LSQ) gives Z₀ = 16.7: **Schur gluing + iterative D2 core is infeasible**; it requires 57's exact coupled core (ε = ε_round) on **every** harmonic of the core | PROVED form; threshold INDICATIVE |
| 5 | θ_T window, hard (Z₀ < 1) | lower c_gt/(1 − z_gc − z_gg), upper 1/(gβε + c_tg). Plug-ins, ε = 1e-6: **[1.25, 49.7]** (z_gg = 0.5), **[0.63, 49.7]** (z_gg = 0.1). Both edges set by **placeholder** time-tail entries 13/14 of 64 | form PROVED; edges = placeholders |
| 6 | θ_T window, soft (Z₂ non-degradation) | θ_T ≳ B_I/L_S = **7.5** (bridge ≤ core Lip on row S) and θ_T ≲ a_SS L_S/(g(λ_tc L_S + 3.17C_∇)) = **44** (row T ≤ row S) | INDICATIVE |
| 7 | Non-empty at current estimates? | **Yes iff ε ≲ 3e-3** (and the time-tail placeholders stand). At ε = 0.1 (64 plug-in): **EMPTY** | INDICATIVE |
| 8 | Optimal θ_T and target | ε = 1e-6: θ_T* = **30.6**, Z₀ = 0.62 (row g), Z₂ = 2.6e6 (row S), target **7.1e-12**; with z_gg = 0.1: θ_T* = **12**, Z₀ = 0.24, Z₂ = 3.3e6, target **2.1e-11**; bridge off or κ_R-reading: 3.5e-11 | INDICATIVE |
| 9 | 58's "window closes iff κ_ct·C_∇ ≲ 10³" | **Superseded.** κ_ct·C_∇ now enters only the θ-free product a_ST·Lip_T = 260 κ_ct C_∇, against a_SS L_S = 2.0e6: harmless up to κ_ct C_∇ ~ 7e3 | INDICATIVE |
| 10 | Bridge row κ_R² (47/54/64) vs κ_R (58's "≈20") | **Unresolved discrepancy**, flagged (§4). Target moves 2.1e-11 → 3.5e-11; the window is unaffected | OPEN |

## 1. ‖A‖ blocks (replaces 54 §6 "‖A‖ blocks")

Norms: X_E = max(‖x_S‖, θ_T‖Δu_t‖), Y_E = ‖y_S‖ + θ_Y‖y_T‖, θ_Y = 1 (64 §1: all products θ_Y-invariant). Y_T is the **tail-tested** residual; the core-tested residual belongs to Y_S. (54/63 took Y_T = all of L²(D) with C_T = CQ; in the Schur split that core component is in Y_S, so κ_Q is replaced by ‖C‖ on Y_S's core rows. 63 R3's κ_Q b-slot risk therefore moves into ‖C‖ = A_core, it does not disappear.)

From A_D = [[C + C L_ct Σ⁻¹L_tc C, −C L_ct Σ⁻¹], [−Σ⁻¹L_tc C, Σ⁻¹]] and Lemma M (‖A‖ = max_{ij}(s_i/t_j)‖A_ij‖):

| block | Schur form | scaled bound | float (g = 82.1) | was (54 §6) |
|---|---|---|---|---|
| A_SS | C + C L_ct Σ⁻¹L_tc C | A_SS0 + κ_ct g λ_tc | 3.88e3 + 82.1 κ_ct λ_tc | C_S = 1.56e3 |
| A_ST | −C L_ct Σ⁻¹ | κ_ct g | **82.1 κ_ct** | κ_Q/θ_Y |
| A_TS | −Σ⁻¹L_tc C | θ_T g λ_tc | **82.1 θ_T λ_tc** | 69.8 θ_T κ_tc |
| A_TT | Σ⁻¹ | θ_T g | **82.1 θ_T** | 69.8 θ_T(1 + κ_tcQ) |

Definitions: κ_ct = ‖C L_ct‖_{T→X_S}; λ_tc = ‖L_tc C‖_{Y_S→Y_T} (= 54's κ_tc; 54's κ_tcQ is no longer needed); β = ‖L_tc‖_{X_S→Y_T}; g ≥ ‖Σ⁻¹‖_{Y_T→T} from γ_Σ ≥ γ_T − λ_max(sym L_tc C L_ct)₊ (62 §4.3(b)). All four are certinv band outputs (D1-c); **β is new to the D1-c list**, κ_tcQ can be dropped.

**Y₀** (blockwise): Y₀ ≤ max(‖C F_c‖ + ‖F_rest‖·A_SS0 + κ_ct g ‖F_T − L_tc C F_c‖, θ_T g ‖F_T − L_tc C F_c‖).

## 2. Z₀ of the D-block, inexact core [PROVED]

With C L_cc = I − R and the four blocks above,
- (AL)_cc = I − R − C L_ct Σ⁻¹L_tc R,
- (AL)_ct = C L_ct + C L_ct Σ⁻¹(L_tc C L_ct − L_tt) = 0,
- (AL)_tc = Σ⁻¹L_tc R,
- (AL)_tt = Σ⁻¹(L_tt − L_tc C L_ct) = I,

provided Σ is built **with the same C** (Σ̃ of 62 §4.1). So, in the scaled norms,

  row c ⊇ ε(1 + κ_ct g β),  row t ⊇ θ_T g β ε,  ε := ‖R‖_{X_S}.

The t←t entry is 0 (no ‖S‖), the c←t entry is 0 (no κ_ct/θ_T). **The price of the exact block inverse is that the core defect is amplified by κ_ct g β ≈ 164 on row c.** This is the Schur analogue of 64 §2.2, and it is worse: 64 had ε + κ_ct/θ_T on row c, here ε·(1 + κ_ct g β) with no θ_T to trade against.

Note 62 §4.1 states the D-block Z₀ as ε(1 + κ_ct‖L_tc C‖/γ_Σ). The exact computation gives ε·κ_ct·‖L_tc‖·g (β, the bare coupling on X_S, not λ_tc = ‖L_tc C‖): R sits to the right of L_tc. Using R' = I − L_cc C instead gives λ_tc-type factors but moves R' to Y-side; either is fine if used consistently. Flag for 62.

Remaining Z₀ entries unchanged from 64 §2.3 (7–19); the θ_T-dependent ones are 13 (t←g, θ_T c_tg), 14 (g←t, c_gt/θ_T), 17 (e←t, C_TA/θ_T).

## 3. Lip rows and Z₂ (replaces 54 §6 "Lip rows" / "Z₂ products")

Lip rows are 54 §6's, with c_E = 1 (58), Λ_P = 6.025:

| Y-row | row | value |
|---|---|---|
| S | core × core | L_S = 506 (σ* = 1.39) |
| S | tail → interface bridge (both orders) | B_I/θ_T, B_I = 2κ_R²·0.5642/Λ_P = **3.80e3** (κ_R reading: 26.7) |
| S | tail → T-row derivatives | 2κ_R C_TA/θ_T (GAP; 0 iff A tail-free) |
| T | (c,c) | 3.168 C_∇ |
| T | (c,t)+(t,c) | 0.2347(1 + 0.166 C_∇)/θ_T |
| T | (t,t), ×2 per C8 | 0.7447 (K_T/287)^{½}/θ_T² |

Z₂ = max(Z₂^S, Z₂^T):
- **Z₂^S = a_SS(L_S + B_I/θ_T) + κ_ct g·Lip_T** = 1.96e6 + 1.48e7/θ_T + 260 κ_ct C_∇ + O(1/θ_T);
- **Z₂^T = θ_T g(λ_tc L_S + 3.17 C_∇) + g λ_tc B_I + O(1)** = θ_T(4.16e4 λ_tc + 260 C_∇) + 3.1e5 λ_tc.

Compared with 54 §6: the "A_TS × Lip_S = 3.53e4 θ_T κ_tc" row survives as 4.16e4 θ_T λ_tc (g replaces ‖T‖), and 54's 22/κ_tc cap becomes the soft cap θ_T ≲ 44 at λ_tc = 1 (A_SS0 is now 3.88e3, not 1.56e3). The A_ST × Lip_T row is now κ_ct-weighted and θ-free. The bridge enters row T **θ-free** (g λ_tc B_I = 3.1e5), so it cannot be scaled away on that row.

## 4. The window

**Hard (Z₀ < 1):**

  c_gt/(1 − z_gc − z_gg) < θ_T < (1 − …)/(g β ε + c_tg),  and  ε(1 + κ_ct g β) + z_cg + z_ce < 1.

Non-empty iff c_gt(g β ε + c_tg) < 1 − z_gc − z_gg **and** ε < (1 − z_cg − z_ce)/(1 + κ_ct g β) ≈ 5.2e-3.

**Soft (Z₂ not degraded by T):** B_I/L_S ≈ 7.5 ≲ θ_T ≲ a_SS L_S/(g(λ_tc L_S + 3.17 C_∇)) ≈ 44. Non-empty iff **B_I g (λ_tc L_S + 3.17 C_∇) ≲ a_SS L_S²**, i.e. λ_tc ≲ 2.6 at C_∇ = 10 (κ_R² bridge). With the κ_R bridge reading it is non-empty for λ_tc ≲ 370.

**Numbers** (`b12_theta_window.log`):

| scenario | Z₀ < 1 window | θ_T* | Z₀ (row) | Z₂ (row) | target | θ_T with target ≥ 1e-12 |
|---|---|---|---|---|---|---|
| 64 plug-in, ε = ‖E^p‖ = 0.1 | **EMPTY** (row c = 16.7) | — | — | — | — | none |
| ε = 1e-2 | EMPTY | — | — | — | — | none |
| ε = 5e-3 | [0.63, 2.31] | 2.26 | 0.98 (c) | 8.9e6 | 7.8e-15 | none |
| ε = 3e-3 | [0.63, 3.75] | 2.42 | 0.65 (c) | 8.4e6 | 1.9e-12 | [1.14, 2.82] |
| ε = 1e-3 | [0.63, 9.77] | 3.4 | 0.35 (t) | 6.6e6 | 8.0e-12 | [1.13, 8.0] |
| **ε = 1e-6, z_gg = 0.5** | [1.25, 49.7] | **30.6** | 0.62 (g) | 2.6e6 (S) | **7.1e-12** | [3.1, 42.7] |
| **ε = 1e-6, z_gg = 0.1** | [0.63, 49.7] | **12** | 0.24 (g) | 3.3e6 (S) | **2.1e-11** | [1.13, 42.7] |
| same, λ_tc = 10 | [0.63, 49.7] | 6.7 | 0.28 | 5.9e6 | 8.0e-12 | [1.41, 19.6] |
| same, κ_ct = 10 | [0.63, 49.7] | 12 | 0.24 | 3.9e6 | 1.6e-11 | [1.25, 41.5] |
| same, C_∇ = 100 | [0.63, 49.7] | 12 | 0.24 | 3.4e6 | 2.1e-11 | [1.13, 41.7] |
| same, g = 46.4 (−Δ pairing) | [0.63, 49.7] | 12.1 | 0.24 | 3.3e6 | 2.2e-11 | [1.12, 42.9] |
| same, bridge off / κ_R reading | [0.63, 49.7] | 12 | 0.24 | 2.1e6 | 3.5e-11 | [0.75, 43.3] |

**Optimal θ_T:** θ_T* ≈ 12 (z_gg = 0.1) to 31 (z_gg = 0.5), set by the balance of the g←t placeholder c_gt/θ_T (Z₀) against the bridge term a_SS B_I/θ_T (Z₂^S), with the hard cap ≈ 50 from c_tg. **Resulting target 0.7–2.1e-11** at ε ≤ 1e-6, i.e. above the 1e-12 working target by ×7–21, and ×3–10 above 64's consistent-GP-E 7.5e-13–1.3e-12 (the gain is the removal of κ_ct/θ_T from Z₀).

**Bridge discrepancy.** 47 §3 / 54 §6 / 64 carry κ_R² (tail sup-weight κ_R × core-weight κ_R); 58 §0 quotes "κ_R·0.564/Λ = 20.1 per unit ‖Δu_t‖ (not ~600)". The per-unit bridge constant is κ_R·0.564/Λ, but the Lip entry multiplies it by the weight of the core slot it lands in, which is again ≤ κ_R. I carry κ_R² as the conservative reading. It changes the target by ×1.6 only (it is not the binding term once ε is small).

## 5. What binds, in order
1. **The core defect ε must be ≲ 3e-3 on every harmonic in the Schur-glued core** (row c amplification 1 + κ_ct g β ≈ 165). This makes 57's exact coupled core mandatory and makes the 63–65 referee's "25 < |k| < K_E uncoupled band" a **hard blocker** for this gluing (57 §2: ‖E‖ ~ 1e3 there).
2. The window edges and θ_T* are set by **placeholder** time-tail entries (z_gg, c_gt, c_tg; 64 R8). Until they are derived, the window is a statement about placeholders.
3. Z₂^S: a_SS·L_S = 2.0e6 plus the bridge 1.5e7/θ_T. A_SS0 = 3.88e3 is 63's floor, not an estimate (63 R3/R8: A0/A1 up to ~5e6).

## 6. Self-referee (adversarial)
- **R1. Is (AL)_ct = 0 really exact with certinv's C?** Only if Σ̃ is formed with the *same* C that sits in A. If γ_Σ is certified for exact Σ but A uses C̃, an extra (I−AL)_ct = C L_ct Σ⁻¹(Σ − Σ̃) term appears, of size κ_ct g ‖L_tc(C − C̃)L_ct‖ ≲ κ_ct² g β ε'. It is O(ε) and folds into row c's amplification, but it must be booked. Also 62 G1's O(εκ_ct²) term in γ_Σ̃ applies.
- **R2. θ_Y = 1 wlog** holds (A_·T ∝ 1/θ_Y, Lip_T, F_T ∝ θ_Y); checked in the script by construction.
- **R3. The ε threshold uses β = 1 (plug-in).** β = ‖L_tc‖_{X_S→Y_T} is a bare coupling, O(sup|U|Λ + G) in natural units, and X_S is a weighted sup-type norm; β could be ≫ 1, which tightens ε further (ε < 0.85/(1 + κ_ct g β)). This is the most sensitive un-estimated number in the doc.
- **R4. Y_T redefined** as the tail-tested residual. That is the natural Schur split, but 63's A-assembly and 65's Y-budget use Y_T = L²(D); they must be restated consistently, or the κ_Q route kept (then a_ST = κ_Q + κ_ct g(1 + λ_tcQ), i.e. 54's form plus the Schur term).
- **R5. Soft-window edges are "non-degradation" heuristics**, not constraints; the real object is the scanned target, reported.
- **R6. The script is float**, the scan grid is 4001 log points (θ_T* resolved to ~0.5%); nothing here is interval arithmetic. PASS would still need all inputs C-R and re-evaluation with θ_T a fixed rational.
- **R7. K_T = 287 in the (t,t) row** is 54's; 60 kills K_GP = 287 for GP but under GP-E K_T = K_E ∈ [130, 340] (59). The row is O(1/θ_T²) and changes nothing at θ_T ≥ 1 (K_T = 130 row in log identical).
- **R8. Dependence on 72** is argued in the header from the sensitivity rows. If 72 concludes γ_Σ is not certifiable in either pairing, every a_·T block is unbounded and this doc is void.

## 7. For the ledger (not edited; the owner applies)
- 54 §6: SUPERSEDED by 75 (Schur blocks; window c_gt-limited below, c_tg/ε-limited above; no κ_ct lower edge).
- 58 §0 row "Window κ_ct·C_∇ ≲ 10³": SUPERSEDED (θ-free, harmless to ~7e3). Bridge κ_R vs κ_R²: OPEN discrepancy.
- 62 §4.1 Z₀ formula: correct to ε(1 + κ_ct g β), β = ‖L_tc‖_{X_S→Y_T}.
- D1-c: add β; drop κ_tcQ.
- NEW necessary condition: ε_core ≲ 3e-3 on all core harmonics under Schur gluing ⇒ 57 exact coupled core on all |k| < K_c (BLOCKER 3 hardens).
- Indicative target at ε ≤ 1e-6: 7e-12 (z_gg 0.5) – 2.1e-11 (z_gg 0.1), θ_T* ≈ 12–31.
