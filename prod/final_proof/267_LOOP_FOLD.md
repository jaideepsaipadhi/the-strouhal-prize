# 267 — Biot–Savart loop with the M[f_r] fold (Referee 265 R4/(iv)) and Z1/Z2 re-assembly (Referee 265 (v))

Parameters: ν = 2/65, R₀ = 200, e^{−τ₀/2} = 0.07071, D ∈ [1.36, 1.47] (point ends and a D-scan; 253), core (λ₀, R) = (0.98, 7), g = 0.96642, C² cut (no χ enters). c_d is a parameter: 0.943 (Hermite IND, 264), 1.8 (265's target), 3.04 (crude rigorous w-bound, 264).
Rows (IND, R = 100 stand-in, as 265): F₀ʳ 0.382, F₁ʳ 0.425, F₀τʳ 0.74, B₀ʳ 1.334 ⇒ c₁ = 3.977.
Scripts (scratchpad `a267/`):
- `fold267.py`: a(τ) profile of 265 §3; window constants **(F)** all frozen at a(τ₀) and **(T)** time-dependent (§1.2); env lines for the loop. Float on arb-upper inputs (r8c_Dint config), < 3 s.
- `loop.py` = a253 `arb206_loop_Dint.py` with T, C_L, Zn read from env (Referee 253 R3 fix): LP_T = ‖T~‖_w 1.675123, LP_CL = C_L~^w 1.351496, LP_Z = ‖Z‖_w 0.999999, all r8c (0.98, 7) upper bounds. arb.
- `run.sh D c_d`: fold267 → loop (F) and (T). `sweep.txt`: all runs below.
- `z2fold.py`: Z2_par (219c single phase λ₀ 0.15, R 7) with the level-1 fold, and C_M at (0.98, 7). arb, ≈ 2 min per D.
Command: `OMP_NUM_THREADS=1 bash run.sh <D> <c_d>`; `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> python3 z2fold.py`.

## 0. P1 = nan (265 §4) diagnosed
The loop has β = ¼ + r/2 and c_split = (π(1−2β))^{−½}. So it needs **r = (1−a)g < ½**, i.e. a > 1 − 1/(2g) = 0.483. 265's P1 fed a_eff = 0.26 / 0.30, giving r = 0.71 / 0.67, β > ½ and a NaN. This is not a bug. Also, r is **not free**: the Schur weight e^{−r|τ−t|} must be dominated by the propagator. With a(τ) nonincreasing, the only uniform choice is r ≤ r₀ = (1−a(τ₀))g. The loop increases with a on [a(τ₀), 1) (D 1.47: 1.28 at a 0.70 → 1.45 at 0.78), so **r = r₀ is the best honest choice**.

## 1. Loop
### 1.1 (F) everything frozen at a(τ₀). Status: **FAILS (arb loop; rows IND)**
The inputs are Gw, n₀, n₁, LkJ, m₂ from r8c `b0A()` at a = a(τ₀), and the loop's a = a(τ₀).

| D | c_d | a(τ₀) | Gw / n₀ / n₁ / LkJ / m₂ | b0_A | **loop (F)** |
|---|---|---|---|---|---|
| 1.36 | 0.943 | 0.7168 | 3.840 / 5.272 / 8.182 / 8.033 / 21.92 | 28.96 | **1.481** |
| 1.47 | 0.943 | 0.7815 | 4.904 / 6.928 / 10.90 / 11.45 / 32.91 | 41.10 | **3.158** |
| 1.36 / 1.47 | 1.8 | 0.798 / 0.862 | — | 43.5 / 73.0 | **3.11 / 9.76** |
| 1.36 / 1.47 | 3.04 | 0.915 / 0.979 | — | 130 / 925 | **29.0 / 3033** |

265's 0.402 / 0.566 is **withdrawn** (R4 confirmed). The honest frozen bracket is ≥ 1 everywhere.

### 1.2 Time-dependent window constants. Status: **formulas PROVED (same ODE as 265 §3 / A_ROUND4 l.726); values float-on-arb-inputs, sup_t sampled (IND for the sup)**
Let ρ(s) := 1 − a(s), with s = τ − τ₀. ρ is nondecreasing, because a_g(ε), Δa(s) ↓ and d₂ is constant (Referee 265 R3). Level 2 gives Q′ ≤ −gρQ + S²/ρ with Q(0) = 0. The data are per unit window: sup_J ∫_J S² ≤ 1, and S = 0 for s < 0. Then:
- **Gw(t)² = Σ_{j≥0, t−j>0} exp(−g∫_{t−j}^t ρ) / ρ(max(t−j−1, 0))**. Take max 1/ρ at the left end of each window, and use a left-Riemann lower bound for ∫ρ. For constant a this reproduces r8c's 1/((1−a)(1−e^{−r})) (checked to 4 digits).
- **LkJ(t)² = (Gw(t)² + 1/ρ(t))/ρ(t)**. On J = [t, t+1], ∫_J ρX² ≤ Q(t) + ∫_J S²/ρ, and ρ ≥ ρ(t) on J.
- n₀(t) = Gw(t)/(√g q_e), n₁(t) = √((Gw/(1−ε₀C_T~))² + n₀²), with q_e = 1 − ε₀‖T~‖ kept at ε₀ (conservative).
- m₂(t) = c_τ(t)LkJ(t) + 1/q_e, with c_τ(t) = ((1+a(t)) + ε₀T/(2gq_e))/q_e.
- The loop takes **sup_t of each constant separately** (conservative, because the loop is increasing in each). The loop's own a (r, and the (1+a) in m₃) = a(τ₀).
- Grid h = 0.01 over t ∈ [0, 60]. The argmax of Gw, n₀, n₁ is at t ≈ 1.02; the argmax of LkJ and m₂ is at t = 0.02. At t = 60, Gw = 1.28.

### 1.3 Loop (T). Status: **c_d 0.943: CLOSED (arb loop, rows IND) for D ≤ 1.40 only; FAILS at D ≥ 1.42. c_d 1.8 and 3.04: FAIL on the whole interval**

| c_d \ D | 1.36 | 1.38 | 1.40 | 1.42 | 1.44 | 1.47 |
|---|---|---|---|---|---|---|
| a(τ₀), c_d 0.943 | 0.717 | 0.728 | 0.740 | 0.752 | 0.763 | 0.782 |
| **loop (T), 0.943** | **0.819** | **0.899** | **0.991** | 1.098 | 1.221 | **1.449** |
| loop (T), 1.8 | 1.373 | 1.554 | 1.773 | 2.041 | 2.375 | 3.052 |
| loop (T), 3.04 | 5.68 | 7.52 | 10.44 | 15.5 | 25.6 | 80.3 |

sup_t constants at c_d 0.943 (Gw / n₀ / n₁ / LkJ / m₂; b0_A = n₀+n₁+m₂/√2):
| D | (T) | b0_A (T) | r8c base, no M (253) |
|---|---|---|---|
| 1.36 | 2.379 / 3.266 / 5.069 / 4.875 / 13.77 | **18.08** | 16.57 |
| 1.47 | 2.720 / 3.843 / 6.048 / 6.253 / 18.52 | **22.99** | 20.55 (loop 0.938–0.941) |

- The time-dependent derivation roughly halves the loop against (F): 1.48 → 0.82 and 3.16 → 1.45.
- **It does not close at D 1.47.** Against the no-M base (0.941), the fold costs ×1.54 at D 1.47. The loss comes from the loop's own a(τ₀) = 0.78 (r₀ = 0.21, ρ_q large). It does not come from the window constants: those are only 12% above base.
- The D-threshold at c_d 0.943 is **D ≈ 1.401**. The orbit drags (1.391 R = 100; 1.452–1.456 R = 200) straddle it. **The R = 200 drag fails.**
- Remaining lever (not derived): a time-dependent Schur weight in the Biot–Savart step, r(τ) = gρ(τ), replacing r₀. It is bounded below by the "free-r" experiment: with the (T) constants at D 1.47 and the loop's a lowered to 0.70 / 0.60 / 0.50, the loop is 1.277 / **1.166** / 1.299. So **even an ideal time-dependent weight leaves the loop ≥ 1.17 at D 1.47.** At D 1.47 the fold route needs smaller rows or a different Biot–Savart estimate, not better bookkeeping.

## 2. Z1/Z2 re-assembly with the folded constants. Status: **REDUCED (arb constants, IND rows; Y-formula of 219/247)**
### 2.1 Folded first-level constants (c_d-independent: level 1 uses c₁, not c_d)
| D | Γ base → fold | Γ_g base → fold | Z2_par base → fold (λ₀ 0.15, R 7) | C_M/√R₀ (0.98, 7) |
|---|---|---|---|---|
| 1.36 | 1.699 → **1.770** | 3.750 → **4.782** | 1443.7 → **1483.2** (Γ 9.893 → 10.164) | 0.13314 |
| 1.47 | 1.778 → **1.898** | 4.075 → **5.210** | 1485.7 → **1526.4** (Γ 10.181 → 10.460) | 0.13314 |

- Z2_par fold: μ(ε) += ε c₁/A, g → g/(1+εF₀/A), output × √((1+ε₀F₀/A)/(1−ε₀F₀/A)).
  - Only ×1.027: the λ₀ 0.15 rate g = 0.136 is slow, so the Γ-sup is set at late τ, where e^{−τ/2} is small.
  - Base 1485.7 at D 1.47 reproduces z2_ball (1486) ✓.
  - Caveat: the rows are (0.98, 7)-weight rows. The drift bound |2m′| ≤ R/2 holds on the same core, and the λ₀ 0.15 tail has m′ smaller.
- Z1:
  - Z1_Mr ≡ 0 (absorbed, 265).
  - The Γ_g-carrying Z1 line of 207 (k₁ trace, 7.87e-4·Γ_g·ε₀‖T~‖) scales by ×5.21/4.0086 = 1.30, giving ≈ 1.1e-3 per ‖h‖. Negligible.
  - No other Z1 entry uses Γ or Γ_g (221 (H5) list). The chain Z1 is otherwise unchanged.

### 2.2 Y requirement (DtN, b = 260; Z2 = Z2_par + 23 + ΔZ2_00 + 303 (247 tail, t = 1) + 36.7 (core); ΔZ2_00 = b0_A·C_M/√R₀ − 2.470 (219))
| D | c_d | b0_A (T) | Z2_00 | Z2 | **Y ≤ ·(1−Z1)²(1−η)** |
|---|---|---|---|---|---|
| 1.36 | 0.943 / 1.8 / 3.04 | 18.08 / 23.55 / 46.27 | 2.41 / 3.14 / 6.16 | 1846 / 1847 / 1850 | **5.21e-7 / 5.21e-7 / 5.20e-7** |
| 1.47 | 0.943 / 1.8 / 3.04 | 22.99 / 33.03 / 134.8 | 3.06 / 4.40 / 17.95 | 1890 / 1891 / 1905 | **5.09e-7 / 5.09e-7 / 5.05e-7** |
| 1.47, no fold (reference) | — | 20.55 | 2.74 | 1849 | 5.20e-7 |

(F)-frozen b0_A (28.96 / 41.10 at c_d 0.943) changes Y by < 0.1%.
- **The fold costs 2.2% of the Y budget at D 1.47** (5.20e-7 → 5.09e-7). This is almost all Z2_par; c_d is immaterial for Y.
- Against 247's 5.41e-7 (D 1.3635, R 6.5), D and R 7 cost 4%, and the fold costs 2% more.
- **Y is not the binding item. The loop is (§1.3).**
- Neumann variant (b = 69): Y ≤ 1.92e-6 (D 1.47, c_d 0.943).

## 3. Status and what remains
| item | result | status |
|---|---|---|
| P1 nan | r = (1−a)g ≥ ½ ⇒ β ≥ ½; r ≤ r₀ is forced | **diagnosed** |
| loop, all frozen at a(τ₀) | 1.48 / 3.16 (c_d 0.943); worse at larger c_d | **FAILS** (265's 0.40/0.57 withdrawn) |
| time-dependent window constants | Gw(t)² = Σ_j e^{−g∫ρ}/ρ(left); LkJ² = (Gw²+1/ρ)/ρ; n₀, n₁, m₂ pointwise | **PROVED (formulas)**; sup_t IND (grid) |
| loop (T) | c_d 0.943: 0.819 (1.36) … 0.991 (1.40) … **1.449 (1.47)**; c_d 1.8: 1.37–3.05; c_d 3.04: 5.7–80 | **CLOSED only for D ≤ 1.40 at c_d 0.943 (rows IND); FAILS on [1.42, 1.47] and for c_d ≥ 1.8** |
| Γ, Γ_g, Z2_par folded | 1.770/1.898, 4.78/5.21, 1483/1526 | **CLOSED (arb) given rows**; rows IND |
| Y requirement | 5.21e-7 (1.36) / **5.09e-7 (1.47)**·(1−Z1)²(1−η); c_d-insensitive | **REDUCED** (as 247: t rows POD) |
| R₀ = 200 with the fold | fails the loop at the R = 200 drag (1.452) even at c_d 0.943, with ideal r(τ) ≥ 1.17 | **NOT CLOSED**. Fall back to R₀ ≈ 400 (264 (a)+(b)): rerun this doc's (T) loop there (light, arb) |

Open items:
1. Loop at D ∈ [1.40, 1.47]. Options: (a) R₀ ≈ 400 with the fold (T); (b) smaller f_r rows at x ≥ 200 (POD); (c) Biot–Savart estimate with a time-dependent weight, bounded below by 1.17 at D 1.47, so insufficient alone.
2. Rigorous c_d. c_d ≲ 1.8 no longer suffices: at c_d 1.8 the loop fails even at D 1.36. **The target becomes c_d ≲ 1.2 at D 1.36 (linear interpolation of the table) and c_d ≲ 0.95 at D 1.40.**
3. The sup|ηb| tail row (Referee 265 R2) and the E-scale f_r rows at R₀ = 200 (POD) are unchanged.
4. The sup_t in §1.2 is grid-sampled. A rigorous version needs a between-grid bound (monotone pieces; routine).

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 266/267/268
(hostile; reruns in scratchpad a266/, a268/; OMP_NUM_THREADS=1, PPL_NU=2/65)

**R1 (266 §2.1 identities) — CONFIRMED by hand.** With v = e^m k: ‖k′‖²_w = ∫v′² + (m″+m′²)v² (IBP of −2m′vv′); Q_w: middle term gives −½(2m″−½)v² − (2m′−η/2)m′v², the m″ (incl. −jδ_{±R}) cancels exactly, U = −m′²+ηm′/2−¾. Difference W = 2m′²+m″_s−ηm′/2+¾ = 1 on core, r²+r′−λ₀ on tail (using ηr/2 = c+r²); −2j v(R)² ≤ 0 (odd v, both ends). Inequality ‖k′‖² ≤ Q_w+‖k‖² holds.
**R2 (c_d value) — CONFIRMED (arb rerun, 2.5 s).** cd266.py D 1.47: gform 0.9798523153, g 0.9664244307, c_d(g) ≤ 1.451011, c_d(gform) ≤ 1.436004, W_tail ≤ −0.625189, j 1.15434, 2r(R) 1.19132. c_d² ≤ 1/g+1/g² follows from Q ≤ X‖k‖, Q ≥ g‖k‖². Using g < gform is conservative. Caveat inherited: r8c C1 node-count caveat; "√2 is a lower bound for any w" is heuristic (core-only Gaussian), not needed.
**R3 (×1.5 correction) — CONFIRMED.** A_ROUND4 l.274: ∂_η L = (L+½)∂_η, spectrum −(n−1)/2 on φ_n; G ↦ +½ checked. 2(n+1)/(n−1)² at n=3 = 2 vs 8/9; ratio √(9/4)=1.5. 264/265's 0.943 was the f-ladder: all 265/267 "c_d 0.943" rows are optimistic.
**R4 (X convention) — PLAUSIBLE.** r8c (agrp_r8c_Dint.py l.132, 278) uses s1g against the pure-OU ‖Lk‖ in the d₂ commutator, consistent with 266 §1. Not proved from 265's level-2 derivation that εT̃ sits only in a_g; 2.03 sensitivity stays needed.
**R5 (B_w row) — CONFIRMED structure.** w′/w bounded (≤3.5 core, ≤1.1913 tail); sup|ηb| = ∞ argument correct since b(±∞) ≠ 0. B_w ≤ 2.44 is IND on the R = 100 stand-in only.
**R6 (267 frozen failure; time-dependent formulas) — CONFIRMED, one defect.** Frozen loop ≥ 1 is correct. Gw² formula: ρ nondecreasing ⇒ 1/ρ(left) and left-Riemann ∫ρ are the right directions. **Defect: the sup_t is a right-limit at the window-count jumps (argmax t = 0⁺, 1⁺), so the h = 0.01 grid under-reports.** h = 0.001: b0_A 17.663 → 17.956 (+1.7%, R₀ 250, D 1.47); h = 0.0005 loop: 250: 0.664 → **0.681**, 300: 0.350 → 0.356, 400: 0.168 → 0.170. Fix: evaluate at t = k⁺ analytically (the sup is attained at the jump points up to monotone pieces).
**R7 (268 §0 free r) — CONFIRMED.** loop268.py asserts r ≤ r₀ in arb; r enters only β, c_S, c_split, ρ_q, all valid for any admissible Schur rate. Profile R₀ 400, D 1.47: r 0.2/0.3/0.38/0.41/0.415/0.42/0.43/0.45 → 0.2092/0.1802/0.1692/0.16781/**0.16778**/0.16783/0.1682/0.1706: smooth, unimodal, min ≈ 0.415. At R₀ 200/250 best is r = r₀ (loop decreasing in r below r₀), so the correction changes nothing there.
**R8 (268 table) — REPRODUCED** (D 1.47, c_d 1.451, R 7): R₀ 200 **2.1496**, 250 **0.6631**, 400 **0.1678**. Monotone in R₀ as sup over x ≥ R₀: correct by definition, but only for true rows; the stand-ins are R = 100-orbit values at r 60–95, so the monotonicity argument does not certify them for any R₀.
**R9 (§5 interior cost; dd_bounds) — CONFIRMED hard-coding** (dd_bounds.py l.89–90 dd_recip on [1,100]; l.158/195/572/583 uniform_geometric R=100). Already a defect at R = 200. Cost table is an estimate (labeled so); fine.
**R10 (R₀ = 200) — out under stand-in rows, not "definitively".** c_d cannot fall below ≈1.414 (266), so the c_d lever is exhausted. Row-scaling at R₀ 200, D 1.47, c_d 1.451: rows ×0.7 → 1.270, ×0.5 → 0.976, ×0.4 → **0.871**. R₀ = 200 revives only if true x ≥ 200 rows are ≲ 0.45× stand-in (POD). Not to be planned on.

**Verdict.** 266 c_d = 1.451: CLOSED (arb) under R4's convention. 267: CONFIRMED (formulas), sup_t grid defect +2.5%. 268: CONFIRMED with grid correction. Minimal R₀ at stand-in rows: 250 (0.681, too thin: fails rows ×1.5 and c_d 2.03 at R 6). **Minimal safe R₀ = 300** (0.356; rows ×1.5 0.53; fails rows ×2). **Robust choice R₀ = 400** (0.170; rows ×2 0.28). R₀ = 200: out unless rows shrink ≥ 2.2×.
