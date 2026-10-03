# 253. Group A with an interval drag: D ∈ [1.36, 1.47]. Every D-dependent constant rerun at Re 65 (ν = 2/65, R₀ = 200, β = 13)

This answers referee 252 R17: agrp_r8c l.41 used `arb(_D)`, a point value, and 1.3635 is the small-domain FreeFEM drag.
The scripts are in re65/ (`agrp_*_Dint.py`) and scratchpad `a253/`. Env: `PPL_NU=0.03076923076923077`, `PPL_D` = `x` (point), `lo,hi` (the arb interval `arb(lo) ∪ arb(hi)`), or `[m +/- r]`.
Every run in this doc took ≤ 3.7 min, single-threaded.

## 1. The D interval. Status: **CHOSEN; the enclosure of the true drag is OPEN (certificate item)**

| source | C_d |
|---|---|
| FreeFEM, small domain (gal_checks) | 1.362–1.367 (the old point 1.3635) |
| FreeFEM, large domain | 1.4645 |
| orbit R = 100 | 1.391 |
| orbit R = 200, degree 10 | 1.4557 |
| orbit R = 200, degree 14 (converging, \|R\| 0.06) | ≈ 1.452 |

- **D ∈ [1.36, 1.47] = 1.415 ± 0.055.** Every value in the table lies inside it. The top end leaves 0.4% headroom over FreeFEM-large (1.4645) and 1% over the R = 200 degree-10 orbit.
- D is the drag of the solution the proof actually constructs: D = −∮(σn)₁ of the certified orbit, time-averaged. It enters group A only through A = D/√(4πν) and ε₀ = A R₀^{−½}.
- **Requirement on the final certificate:** it must supply a rigorous enclosure [D̄ − r_D, D̄ + r_D] ⊂ [1.36, 1.47] of the time-mean drag of the NK solution. That means the drag functional evaluated on the ball, with the ball radius propagated through the trace.
  Until that exists, D is OPEN as a number. Everything below holds for **every** D in the interval.
- Scaling: A ∈ [2.18714, 2.36404] and ε₀ ∈ [0.154655, 0.167163]. At the top end A is ×1.07811 of the old value.

## 2. How D is carried through the scripts, and monotonicity

### 2.1 The copies (no other change)
| script | how D enters | mechanism in the `_Dint` copy |
|---|---|---|
| agrp_r8c, agrp_CL, agrp_phi, agrp_r7a (arb parts), a219/r8c_trace (→ z2_219c), arb206_loop, arb236, a199_consts | `arb(_D)` → A, ε₀ | `_Dparse`: `lo,hi` becomes the arb **interval**, so ball arithmetic gives a rigorous enclosure with no monotonicity assumption |
| agrp_r8a, agrp_r8b, agrp_r8b_re65_lkj (mpmath) | `mp.mpf(_D)` | uses `_DHI` = the upper endpoint; this is valid by Lemma M |
| agrp_f0off | not at all (only the env line) | D-independent, no rerun needed |

### 2.2 Lemma M (monotonicity in ε₀)
Every group-A quantity below is **non-decreasing in ε₀**, so it is non-decreasing in D, and the top end D = 1.47 is the worst case. The "bad" quantity is the one reported.

The only exceptions are the B2 gap caps (the δ = m/(2πR₀) drift), which are non-increasing in ε₀. Their worst case is also at D = 1.47.

Proof, term by term (all other inputs positive and fixed):
- **r8c C3.** Γ = (1+ε₀T)/(1−ε₀T)·exp∫₀^{ε₀}2(c₂(e) − g(1−k(e))/e)₊de. The prefactor increases and the integrand is ≥ 0.
- **Γ_g.** Γ_g = e^I/(1−ε₀T)·min_{t∈(0,1]}[2 log(1/t) + 1/δ(ε₀t)]. Here δ(e) = g(1−k(e)) − e c₂(e) is decreasing in e, so every member of the min increases with ε₀. The substitution s = ε₀t is exactly the code's es = e0·j/400.
- **a_g, d₂, Γ₁.** a_g = ε₀[(C_L + ε₀l)/(1−ε₀C_L) + Z/(g(1−ε₀T))] is increasing. d₂ increases with a_g, and so does Γ₁ = 1/((1−a_g−d₂)√g).
- **b0A.** G_w = [(1−a)(1−e^{−(1−a)g})]^{−½} is increasing in a. n₀, n₁ and m₂ are increasing in (G_w, a, ε₀), since q_e = 1−ε₀T decreases. LkJ is increasing in a.
- **r8b / arb206 loop.** The loop is a positive combination of ε₀·μ·‖D·‖ and ε₀²-entrainment terms. It is increasing in ε₀ and in (n₀, n₁, LkJ, m₂, a); 206 §1c states the latter. Those inputs are increasing in ε₀ by the r8c items above.
- **r8a.** D_f0 = ε₀√W and ε₀(ν/R₀)Comm_φ are linear in ε₀.
- **arb236 / a199 §5.** The margin m(η) = … − T η e^{−η²/4} − c has T = βA√ν. So the margin decreases in D, and B = e^{0.2η_b²}C_mv·Mf(m) increases.

Status: **PROVED**. The sweeps in §3.2 are consistent with it: every quantity is monotone over D ∈ {1.3635, 1.40, 1.44, 1.445, 1.45, 1.4557, 1.47}.
Where both an interval run and an endpoint run exist, the interval run's upper bound is ≥ the endpoint run by 0.1–1% (dependency). **The table quotes the interval run (rigorous with no lemma) and gives the endpoint in brackets.**

## 3. Reruns

### 3.1 Table: old point D = 1.3635 against the interval D ∈ [1.36, 1.47] (worst case)
| constant (source) | old (D 1.3635) | **D-interval, worst** [endpoint 1.47] | ×/Δ | threshold | verdict |
|---|---|---|---|---|---|
| A; ε₀ | 2.19276; 0.155052 | 2.36404; 0.167163 | ×1.0781 | — | — |
| βA√ν (199 §5 deficit coefficient) | 5.00027 | 5.3908 | ×1.078 | — | — |
| **r8c (λ₀ 0.98, R 6) = the 199/206 FINAL set** | | | | | |
| ε₀C_T̃^w (transferred) | 0.4129 | 0.4451 | | < ½ | OK |
| Γ | 1.7019 | 1.7806 [1.7806] | +4.6% | — | — |
| Γ_g | 4.0086 | 4.5532 [4.3368] | +13.6% | — | — |
| a_g (+d₂) | 0.5643 (+0.00564) | 0.6302 (+0.00583) | | a_g + d₂ < 1 | OK |
| Γ₁ | 2.4103 | 2.8484 [2.8484] | +18% | — | — |
| G_w; n₀; n₁; m₂ | 2.655; 3.718; 5.855; 12.442 | 3.116; 4.486; 7.187; 16.382 [3.093; 4.453; 7.134; 16.296] | m₂ +32% | — | — |
| LkJ (formula at a_g + d₂) | 4.669 | 5.817 | +25% | — | — |
| b0_A | 18.371 | 23.256 [23.110] | +27% | — | — |
| Z2_00 = b0_A C_M R₀^{−½} | 2.447 | 3.098 [3.078] | +27% | — | — |
| **BS loop, arb206, ent recomputed, F on both ent** | **0.6943** | **1.1247** [1.1203] | +62% | **< 1** | **FAILS** |
| BS loop, r8b hard-coded ent (not an upper bound for D > 1.3635) | 0.7090 | 1.0998 [1.0955] | | < 1 | FAILS |
| m₃ (D_τ = D) / c_h (D_h = D_τ + c_h D) | 32.02 / 1.2346 | 49.56 / 1.7082 | +55% / +38% | — | — |
| Z2_def (r8b quadratic, per D×D) | 19.32 | 35.71 | ×1.85 | — | — |
| C_BS·n₀ | 1.006 | 1.214 | | — | — |
| **r8c (λ₀ 0.98, R 7): proposed replacement FINAL (§4)** | | | | | |
| g; ε₀C_T̃^w (C_T̃^w 2.49829) | 0.96642; 0.3874 | 0.96642; 0.4176 | | < ½ | OK |
| Γ; Γ_g; a_g (+d₂); Γ₁ | 1.7017; 3.7601; 0.5378 (+0.00515); 2.2259 | 1.7778; 4.2910; 0.6004 (+0.00532); 2.5802 | | | OK |
| n₀; n₁; LkJ; m₂; b0_A; Z2_00 | 3.402; 5.282; 4.266; 11.289; 16.667; 2.219 | 4.020; 6.327; 5.172; 14.422; 20.545; 2.735 | | | — |
| **BS loop (arb206, recomputed ent)** | 0.6262 | **0.9409** [0.938] | | **< 1** | **OK, margin 0.059** |
| m₃ / c_h / Z2_def | — | 41.40 / 1.5223 / 26.35 | | | — |
| **agrp_phi (H-constants, sharp Z)** | | | | | |
| R₀ threshold (2AC_T̃)², H-constant C_T̃ 1.9084 | 70.05 | 81.42 | | < R₀ = 200 | OK |
| R₀ threshold with transferred C_T̃^w 2.66287 (0.98, 6) / 2.49829 (0.98, 7) | 136.4 / 120.0 | 158.5 / 139.5 | | < 200 | OK |
| R₀ 200: ε₀C_T̃; Γ_ref2; a; Γ₁ | 0.2959; 2.5871; 0.5392; 2.1701 | 0.3190; 2.8285; 0.6022; 2.5136 | | | OK |
| R₀ 100 (not used): a; Γ₁ | 0.9313; 14.56 | 1.0655; **FAIL** | | a < 1 | (R₀ = 100 is out) |
| **agrp_CL (crude Round-C_L chain)** | | | | | |
| R₀ 200: a; Γ₁ | 0.8742; 7.947 | 0.9675; **30.80** | ×3.9 | a < 1 | marginal; see §4 note (iii) |
| R₀ 300 / 400: Γ₁ | 3.056 / 2.290 | 3.848 / 2.616 | | | OK |
| **219 Z2_par (r8c_trace + z2_219c, arb interval)** | | | | | |
| ε₀C_T̃^w at (λ₀ 0.15, R 6.5), C_T̃ 3.1252 | 0.4846 | **0.5224** | | < ½ | **single-weight route FAILS** |
| Z2_par (0.15, 6.5) | 1417 (single) | **1457** (2-phase, lever (a): 0.20 → 0.15 at t₁ 0.108) | +2.8% | — | OK via 219 §2 |
| Z2_par (0.15, 7), C_T̃ 2.7349 | 1445 (e0C 0.424) | 1486 (e0C 0.4572, single) | +2.8% | < ½ | OK |
| Y(DtN, b 260) from best Z2_par | 6.68e-7 | 6.50e-7 (1−Z₁)²(1−η) | | | — |
| **r8a** (D_f0; ε₀(ν/R₀)Comm_φ), A3 row | 3.2903; 4.73e-3 | [3.5473; 5.10e-3] (endpoint, Lemma M) | ×1.078 | — | — |
| **r8b B2** gap cap (η_c 31.6 / 20) | 0.9251 / 0.9456 | [0.9248 / 0.9453] | −3e-4 | — | OK |
| **r8b B3** DtN fixed-point fp = 1/(1−ε₀·2.436) | 1.607 | [1.687] | | ε₀·2.436 < 1 | OK |
| **arb236** (β audit): lnB at δ_p 1.78 / 2.51 / 64.1 | 11.0965 / 11.5927 / 55.1005 | 11.0977 / 11.5934 / 55.1005 | +1e-3 | lnB < 58.57 (e^{13√2} cell) | OK (unchanged) |
| arb236 skew exponent, worst row δ_p 64.1 (e13√2) | −6.934 | −6.934 | | < 0 | OK |
| **199 §5**: η_b argmin; b0 boundary factor (C_mv sharp / crude) | 5.583; 2.0341e4 / 2.2174e4 | 5.589; ≤ 2.050e4 / ≤ 2.23e4 | +0.8% | — | — |
| 199 §§1, 3, 4: C_mv 8.4654; F 1.25777; off-wake 6.369; skew max −117.94 | | unchanged (verified: D-independent) | | | — |
| agrp_f0off | — | D-independent | | | — |

### 3.2 Where the old FINAL config breaks (point-D sweep, arb, consistent r8c → arb206 inputs, recomputed ent)
| D | 1.3635 | 1.40 | 1.44 | 1.445 | 1.450 | 1.4557 (R 200 deg-10) | 1.47 |
|---|---|---|---|---|---|---|---|
| (0.98, 6): a_g + d₂ | 0.5700 | 0.5921 | 0.6170 | 0.6202 | 0.6233 | 0.6269 | 0.6360 |
| (0.98, 6): loop | 0.6944 | 0.8075 | 0.9674 | 0.9909 | **1.0148** | **1.0433** | **1.1203** |
| (0.98, 7): loop | 0.6262 | — | — | — | — | — | 0.9383 (interval 0.9409); D = 1.50: 1.0757 |

**(0.98, 6) loses the loop at D ≈ 1.447.** That is below the R = 200 orbit drags (1.452, 1.4557), so the old FINAL set fails **at the drag the orbits actually give**, not only at the edge of the interval.

Other configs at D = 1.47:

| (λ₀, R) | loop |
|---|---|
| (0.9, 7) | 1.119 |
| (0.95, 6.5) | 1.014 |
| (0.95, 7) | 0.9959 |
| **(0.98, 7)** | **0.9383** |
| (0.98, 7.5) | 0.9398 |
| (0.98, 8) | 0.9471 |
| (1.0, 7) | r8c transferred chain crashes/does not produce a C3 line (not pursued) |

Why the loop is so sensitive: it is quadratic-to-cubic in ε₀ through a_g. For example, G_w ∝ (1−a)^{−½}(1−e^{−(1−a)g})^{−½} and m₃ ∝ LkJ·D_h with D_h ∝ ε₀LkJ. A 7.8% change in D moves the loop by 62%.

## 4. Flags and what changes
1. **BS loop < 1: FAILS with the 199/206 FINAL set (λ₀ 0.98, R 6) for D > 1.447, including at the R = 200 orbit drag.** 206's "loop ≤ 0.6943, CLOSED (arb)" is valid only at D = 1.3635 and is **withdrawn as a statement about the true solution**.
   - **Rescue: core R = 7 (λ₀ 0.98).** The loop is ≤ 0.9409 on the whole interval (rigorous interval run), i.e. a margin of 0.059. It needs D ≤ ~1.49.
   - The cost is a core e^{R²/8} factor of 457 instead of 90, and a membership ‖(1+|η|)^{−4}‖_w of 3.186 instead of 1.444.
   - **Every consumer of the (λ₀, R) = (0.98, 6) choice must be re-checked at R = 7.** That includes the b0 boundary chain (b0_A 20.5 against 18.4), Z2_00 (2.74), the k₁ weight used in 195/219's "FINAL k₁ weight (0.95, 6)" row, and anything that uses the core cost. **Not done here: OPEN.**
   - Status of the loop: **CLOSED (arb, interval D) at (0.98, 7), conditional on the switch being admissible downstream.**
2. **219's chosen Z2_par config (λ₀ 0.15, R 6.5) breaks the transferred threshold**: ε₀C_T̃ = 0.5224 > ½.
   - Two replacements hold on the whole interval: lever (a), the 2-phase weight from 219 §2, which is no longer inert, gives **Z2_par = 1457**; the single weight at R = 7 gives 1486 (ε₀C_T̃ 0.457).
   - **Z2_par ≤ 1457 is CLOSED (arb, interval D, class-conditional as 212/219).** Y shrinks by 2.7%.
3. **agrp_CL's crude Γ₁ at R₀ = 200 goes from 7.95 to 30.8** (a 0.9675, close to 1). Every current Re-65 consumer uses r8c's C3 Γ₁ (2.85 / 2.58), not this. If any consumer still uses the crude one, it must switch.
4. **Unchanged or insensitive:**
   - the R₀ thresholds (81 / 159 / 140 < 200);
   - the arb236 B and skew kill (lnB +1e-3; the worst skew exponent −6.93 is unchanged, since it does not depend on D);
   - the 199 §5 b0 factor (+0.8%);
   - the B2 gap cap (−3e-4) and the DtN fixed point (fp 1.687 < ∞).
5. **212 §2 ε_ell has to be recomputed with the new c_h.** c_h is 1.5223 at (0.98, 7) or 1.7082 at (0.98, 6), against 1.2346. Its D-coefficient (ν/R₀)[(1+c₄)c_h + 1 + c₄α] rises by about 20–30%, so the Neumann-defect threshold "D_τ/D < 58" tightens to roughly 45–50.
   Not recomputed here: **REDUCED**, since it is a formula substitution.
6. The r8a numbers use its hard-coded Re-50 (a_G 0.533, g_G 0.9078). Only the ε₀-scaling is updated here, ×1.078.

## 5. Summary
| item | status | key numbers |
|---|---|---|
| D interval | CHOSEN; the true-drag enclosure is **OPEN** (certificate must give [D̄ ± r_D] ⊂ [1.36, 1.47]) | A ≤ 2.36404, ε₀ ≤ 0.167163 |
| scripts accept interval D | DONE | 8 `_Dint` copies in re65/ + a253/ (arb interval; mpmath at D_hi by Lemma M) |
| Lemma M (monotone in D) | PROVED | worst case is always at D = 1.47 |
| r8c C3 (0.98, 6) | CLOSED (arb interval) | ε₀C_T̃ 0.445, Γ₁ 2.85, b0_A 23.26, m₂ 16.38 |
| **BS loop** | **FAILS at (0.98, 6) for D > 1.447** (1.125 at D 1.47); **CLOSED at (0.98, 7): ≤ 0.941**; downstream re-check of R = 7 is OPEN | |
| Z2_par | CLOSED (arb interval, class-conditional) | 1457 (2-phase) / 1486 (R 7); the old (0.15, 6.5) single weight fails, ε₀C_T̃ 0.522 |
| R₀ threshold, arb236 B / skew, 199 constants | CLOSED (arb interval) | essentially unchanged |
| ε_ell (212 §2) | REDUCED (substitute c_h 1.52) | threshold D_τ/D ≲ 45–50 |

## Referee 253/254/255/256 (hostile; reruns in scratchpad a253/, ref_loop7.py, ref_dl.py)
- R1 **Reproduced**: r8c (0.98, 6) at D 1.47 → Γ₁ 2.8484, b0_A 23.110, ε₀C_T̃ 0.4451 ✓; (0.98, 7) sweep row loop 0.938263 ✓; (0.95, 6) direct loop at D 1.47 = **1.1503** (1.3635: 0.7068).
- R2 **Lemma M: ACCEPTED as proof sketch.** Term list correct (Γ_g min-argument OK since δ(e) decreasing and >0). Gaps: the r8b/arb206 loop monotonicity is cited from 206 §1c, not proved here; the k(e), c₂(e) functions must be stated D-independent. §2.2 "interval run ≥ endpoint by 0.1–1 %" is **false for Γ_g** (4.5532 vs 4.3368, +5 %) — harmless (interval is the quoted value) but fix the sentence.
- R3 **Loop at R 7 — rigor defect (small):** arb206_loop hard-codes T = 1.675108, Zn = 0.99998. r8c gives ‖T~‖_w ≤ 1.675370 (R 6) and 1.675122 (R 7), ‖Z‖ ≤ 1.000275 (R 6): the hard-codes are **not upper bounds**. Rerun at (0.98, 7) with T 1.675123, Zn 1.0: loop 0.938267 (D 1.47), **0.941016** (interval, worst inputs). The 0.941 claim survives; pass T, Zn, CL from r8c by env before calling it CLOSED.
- R4 **R = 7 downstream: agree OPEN.** b0_A/Z2_00/Γ₁ at R 7 are computed (20.55/2.735/2.58) but no consumer (199 §5 boundary chain, core e^{R²/8} 457 vs 90, 219 k₁ weight "(0.95, 6)", 212 ε_ell, 255 Z1_Mr) has been rerun. Loop CLOSED is **conditional**; keep that label.
- R5 **Z2_par**: 1457/1486 consistent with a +2.8 % ε₀-scaling; accepted as stated (class-conditional).
- R6 **agrp_CL Γ₁ 30.8**: only current user is 227 (C_LT 1.44877), which is D-independent (D enters agrp_CL only at l.40–42, the crude Γ₁ line). No consumer of the crude Γ₁ found in 219–256. OK.
- R7 **Interaction with 254 δD_R** (IND ≈ 0.0105A₁², 0.028 at A₁ 1.63): if group A's amplitude is the deficit momentum at R₀ (= D − δD_R, or 256's F_tr), its range is ≈ [1.33, 1.47], below the interval's lower end. Lemma M makes the lower end benign only for the increasing quantities; state explicitly that no row needs a **lower** bound on D (256's F₀ ≥ 2.58 and 199 §5 margin are candidates to check). OPEN.
Verdict: §3–§5 numbers correct; loop ≤ 0.941 CLOSED-conditional after R3 fix; D-enclosure and R 7 downstream OPEN.
