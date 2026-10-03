# 270 — One time-weighted framework for the whole group-A chain (level 1, level 2, window constants, loop, b0_A, Z2)

**Parameters**
- ν = 2/65, core (λ₀, R) = (0.98, 7), g = 0.96642, c_d = 1.451011 (266), D ∈ [1.36, 1.47] (point ends + 1.452; Lemma M, 253), C² cut (no χ enters).
- R₀ ∈ {200, 250, 300} (plus 210/225 for the threshold). s := τ − τ₀, **ε(s) = ε₀e^{−s/2}, e(s) = R₀^{−½}e^{−s/2}**.
- Rows: IND stand-ins F₀ʳ 0.382, F₁ʳ 0.425, F₀τʳ 0.74, B₀ʳ 1.334 (c₁ = 3.977), as 265–269.

**Script** `re65/agrp_unified.py` (single file; ≈ 6 s per run, OMP_NUM_THREADS=1):
`OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> R0V=<R0> [CD=1.451011] [RC=7] [ROWS="F0 F1 F0t B0"] [QT=1 EPSOUT=1 ENTW=1 D2DEC=0] [H=0.001] python3 agrp_unified.py`
Outputs: Γ, Γ_g, a(τ₀), Γ₁, a_eff, sup-t window constants, b0_A, loop (unified + 3 variants), Z2_00, Z2, Y. Raw grid: scratchpad `u270_grid.txt`.

**Arithmetic.**
- arb: level 1 (Γ, Γ_g), the r8c config inputs (T̃, C_T̃, Z, C_L, g, C_M), and the Biot–Savart kernel constants (verbatim from loop268).
- Level 2 and loop assembly: floats on arb upper bounds, padded ×(1+10⁻¹⁰), with **monotone cell enclosures** (discretisation oriented safely; the IEEE arithmetic is round-to-nearest, so this is not a rigorous/directed-rounding enclosure — 278, Referee 269/270): every sup over t or τ is over cells, not samples.
- This is **not** an arb certificate for the loop, unlike loop268. Label: **CLOSED (float with monotone enclosures, not rigorous)**.

## 1. The framework. Status: **PROVED (derivation)**, except the items marked in §1.5

### 1.1 One profile
Every ε-coefficient of the chain is pointwise in x, so it enters as ε(s):
- a_g: base convective + Z.
- Δa: the M[f_r] fold, e(s)-rows.
- q_e = 1 − ε(s)T̃ and 1 − ε(s)C_T̃.
- c_τ, and the ε-terms of D_h in m₃.
- the output pairing ε(x) of A_ROUND4 3.2 (S = ε[−(ηG)″/2·Du + G″·Dv]).
- the input ε of the 3.4 flux Φ_τ = 2ε(…).

Hence **a(s) = a_g(ε(s)) + Δa(e(s)) + d₂**, nonincreasing, and ρ(s) = 1 − a(s) is nondecreasing. d₂ is kept constant; its ν/x decay is lever D2DEC and gains 3·10⁻⁴.

### 1.2 One Duhamel pass (level 2)
Q′ ≤ −gρQ + S²/ρ, Q(0) = 0. The propagator is P(t, s) = exp(−g∫ₛᵗρ). Everything below is read off the same P:

| object | data class | formula | cell enclosure (t ∈ [tᵢ, tᵢ₊₁]) |
|---|---|---|---|
| Γ₁² | pointwise S ≤ 1 | sup_t ∫₀ᵗ P(t, s)/ρ(s) ds | Qᵢ₊₁ ≤ Qᵢe^{−gρᵢh} + h/ρᵢ; cell sup ≤ Qᵢ + h/ρᵢ; tail ≤ 1/(gρ_T²) |
| Gw(t)² | unit-window L² | Σ_{j≥0, t−j>0} P(t, t−j)/ρ(max(t−j−1, 0)) | P ≤ exp(−g∫_{tᵢ₊₁−j}^{tᵢ}ρ) and 1/ρ at cell-left (lower Riemann sum); window count uses tᵢ₊₁ |
| LkJ(t)² | unit window | (Gw² + 1/ρ(t))/ρ(t) | ρᵢ |
| n₀, n₁, m₂ | — | Gw/(√g q_e(t)), hypot(Gw/(1−ε(t)C), n₀), c_τ(t)LkJ + 1/q_e(t) | ε, a at cell-left |
| t > TMAX = 60 | — | frozen ρ_T series + old mass | checked ≤ sup ("tail-ok") |

This replaces 267 §1.2's grid sup (Referee R6: under-reports at the jumps t = k⁺) and 265/266's RK4 Γ₁. **h = 0.0005 gives identical output** (loop 1.1969, b0_A 27.089 at R₀ 200, D 1.47).

### 1.3 Level 1 (Γ, Γ_g, Z2_par) is already in this form
- r8c's Γ is exp∫₀^{ε₀}(rate)₊ dε. Since dε = −ε ds/2, this is the Duhamel integral in s with ε(s), and the fold adds εc₁/A and g/(1 + εF₀/A).
- Γ_g is min_t[2 log(1/t) + 1/δ(ε₀t)], again a split in s.
- Z2_par (z2fold268) integrates the arb ODE with e(t) = e₀e^{−t/2}.

**So level 1 needs no change. It is reused (arb).** Z2_par is taken from a268/z2.txt (arb, folded, exact in s).

### 1.4 Loop: window-resolved, ε-weighted
The loop gain is sup over output windows J_τ = [τ−½, τ+½] ⊂ [τ₀, ∞):

**loop ≤ sup_τ e^{−(τ−½)/2}·{ ε₀√(ν/R₀)[μ_u(Σ_j κ_j V_u,j²)^{½} + μ_v(Σ_j κ_j V_v,j²)^{½}] + F·e₀^{−1}·ε₀²√(ν/R₀)·Gerf·[‖(ηG)″/2‖·W_u + ‖ηG″‖·W_v] }**,

where:
- κ₀ = e^{r/2} and κ_j = e^{−r(|j|−1)}. **Derivation (settles 269's open check):**
  - The Schur weight w_t = e^{−r|τ−t|} satisfies ‖·‖²_{J_t} ≤ e^{r/2}‖·‖²_{w_t}.
  - It also satisfies ‖φ‖²_{w_t} ≤ Σ_j e^{−r(|j|−½)}‖φ‖²_{J_{t+j}} for j ≠ 0, and ‖φ‖²_{J_t} for j = 0.
  - The product is Σκ_j‖φ‖²_{J_{t+j}}. Replacing every ‖φ‖_{J_{t+j}} by the same sup gives back ρ_q² exactly.
  - The Schur bound is uniform in t, because the distortion (1+|s|/R₀)^β is.
- V_j is obj(·) (B1 kernels) on window J_{τ+j}, built from the §1.2 constants:
  - pointwise constants (n₀) are sup'ed over the window;
  - window constants (LkJ, m₂) are taken at the window start;
  - m₃ uses a and ε at the window start;
  - everything is enlarged by the τ-cell δ = 0.05;
  - V = 0 for windows before τ₀ (zero extension, φ₁(τ₀) = 0);
  - |j| > 60 uses the κ-tail with the global sup;
  - τ > 30 uses the ρ_q form on late constants.
- The output factor e^{−(τ−½)/2} = ε(left end of J_τ)/ε₀ is the pointwise pairing of 3.2.
- W_u = sup_J (ε(J)/ε₀)(m₂ + n₀/2)_J and W_v = sup_J (ε(J)/ε₀)(m₃ + 2m₂ + ¾n₀)_J. Each is the input ε of Φ_τ, applied pointwise **before** the (cited) weighted Hilbert bound of 3.4.
- r is constant, r ≤ r₀ = gρ(0), scanned over {r₀, 0.3, 0.35, 0.4, 0.42, 0.45} ∩ (0, r₀); the minimum is reported (268 §0).

### 1.5 Status of each ingredient
| ingredient | status |
|---|---|
| a(s) profile, P, Γ₁, Gw/LkJ/n₀/n₁/m₂ formulas | **PROVED** (267 formulas + 265 ODE); enclosure **CLOSED (float with monotone enclosures, not rigorous)** |
| q_e(t), c_τ(t), D_h(t) with ε(t) (lever QT) | **REDUCED**: needs the pointwise-in-τ reading of (I − εT̃) in r8c (the same reading as κ in 265 R1). Gain: n₀ −13%, loop −4.6% (1.255 → 1.197 at R₀ 200, D 1.47) |
| κ_j window-resolved Schur row (L3) | **PROVED** (derivation above; answers 269 §3.1's check) |
| output pairing ε(τ) (EPSOUT) | **PROVED** (3.2 is pointwise in x). **Gain ≈ 0**: the sup sits in the first window |
| input-weighted entrainment (ENTW) | **REDUCED** (3.4 weighted Hilbert constant still CITED, as before). **Gain 0**: the inputs peak at t = 0 |
| d₂ decay | not used (gain 3·10⁻⁴) |

## 2. Results (c_d 1.451011, R 7, stand-in rows; D = 1.452 uses Z2_par at the 1.47 end, per Lemma M)
| R₀ | D | a(τ₀) | Γ | Γ_g | Γ₁ (frozen) | a_eff = 1 − 1/(Γ₁√g) | sup Gw / n₀ / n₁ / LkJ / m₂ | b0_A (joint-in-t) | Z2_par | Z2_00 | Z2 | **Y ≤ ·(1−Z1)²(1−η)** | **loop** (std) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 200 | 1.36 | 0.7647 | 1.7702 | 4.7819 | 1.448 (4.32) | 0.298 | 2.657 / 3.207 / 4.725 / 6.010 / 17.13 | 20.05 (19.34) | 1483.2 | 2.669 | 1846.1 | 5.208e-7 | **0.662** (1.109) |
| 200 | 1.452 | 0.8185 | 1.8748 | 5.1342 | 1.526 (5.61) | 0.334 | 3.047 / 3.725 / 5.513 / 7.793 / 23.10 | 25.57 (24.82) | 1526.4 | 3.405 | 1890.0 | 5.087e-7 | **1.071** (1.962) |
| 200 | 1.47 | 0.8294 | 1.8979 | 5.2104 | 1.545 (5.96) | 0.342 | 3.148 / 3.857 / 5.714 / 8.292 / 24.77 | 27.09 (26.32) | 1526.4 | 3.607 | 1890.2 | 5.087e-7 | **1.197** (2.241) |
| 250 | 1.36 | 0.6613 | 1.6424 | 4.2272 | 1.329 (3.00) | 0.236 | 2.184 / 2.581 / 3.780 / 4.175 / 11.17 | 14.26 (13.65) | 1398.8 | 1.698 | 1760.7 | 5.461e-7 | **0.301** (0.446) |
| 250 | 1.452 | 0.7051 | 1.7017 | 4.4543 | 1.372 (3.44) | 0.260 | 2.353 / 2.813 / 4.135 / 4.795 / 13.27 | 16.33 (15.70) | 1433.8 | 1.945 | 1796.0 | 5.354e-7 | **0.404** (0.625) |
| 250 | 1.47 | 0.7139 | 1.7150 | 4.5029 | 1.381 (3.55) | 0.265 | 2.392 / 2.865 / 4.216 / 4.943 / 13.77 | 16.82 (16.19) | 1433.8 | 2.003 | 1796.0 | 5.354e-7 | **0.430** (0.672) |
| 300 | 1.36 | 0.5894 | 1.5708 | 3.8671 | 1.266 (2.47) | 0.198 | 2.059 / 2.287 / 3.336 / 3.445 / 8.816 | 11.86 (11.28) | 1342.8 | 1.289 | 1704.3 | 5.642e-7 | **0.185** (0.260) |
| 300 | 1.452 | 0.6268 | 1.6187 | 4.0640 | 1.295 (2.72) | 0.216 | 2.070 / 2.434 / 3.563 / 3.790 / 9.991 | 13.06 (12.48) | 1372.6 | 1.420 | 1734.2 | 5.544e-7 | **0.233** (0.334) |
| 300 | 1.47 | 0.6344 | 1.6283 | 4.1027 | 1.301 (2.78) | 0.220 | 2.093 / 2.467 / 3.612 / 3.868 / 10.26 | 13.33 (12.75) | 1372.6 | 1.449 | 1734.3 | 5.544e-7 | **0.244** (0.352) |

Notes on the columns:
- **Y** = [4·Z2·260]⁻¹ with Z2 = Z2_par + 23 + (Z2_00 − 2.470) + 303 + 36.7 (267 §2.2). The "+23 / 303 / 36.7 / b = 260" are still carried from R₀ = 200 (268 §3).
- b0_A = sup n₀ + sup n₁ + sup m₂/√2 is the quoted (conservative) value. "joint-in-t" = sup_t(n₀ + n₁ + m₂/√2) is valid only if b0_A's consumer is a sup-in-t of that sum (**not checked**).
- std = the 268 method (sup constants × ρ_q), but on the §1.2 enclosed constants. It reproduces 269's 2.263–2.270 (2.277 with QT=0).
- Variants at R₀ 200, D 1.47: std 2.241 → L3 only **1.255** → + ε-out **1.197** → + ENTW 1.197.
- The loop argmax is **τ − τ₀ = ½ (the first output window) in every case**. Its split is lin/ent 0.683/0.514 (R₀ 200, D 1.47), 0.256/0.174 (250), 0.151/0.093 (300).
- Γ, Γ_g, a(τ₀), Γ₁ at R₀ 200 agree with 267/268 (1.898, 5.210, 0.829, 1.544) ✓.

### 2.1 R₀ = 200 sensitivity (D 1.47 unless stated)
| variant | loop |
|---|---|
| D 1.40 / 1.42 / 1.44 | 0.804 / 0.893 / 0.998 |
| **row factor for 0.9 (all four rows)** | **×0.805** (D 1.47); **×0.875** (D 1.452) |
| c_d 2.03 | 2.016; at D 1.36: 0.920 |
| rows ×1.5, D 1.36 | 1.527 |
| core R 6 | 1.633 |
| D2DEC | 1.1966 |

### 2.2 R₀ thresholds at D 1.47
| R₀ | stand-in rows | ×1.5 | ×2 | c_d 2.03 |
|---|---|---|---|---|
| 210 | 0.907 | — | — | — |
| 225 | 0.652 | — | — | — |
| 250 | 0.430 | 0.728 | 2.121 | 0.538 |
| 300 | 0.244 | 0.337 | 0.551 | — |

### 2.3 QT-free numbers (QT = 0; added 278 per Referee 269/270 — QT is REDUCED, so these are the ones to quote)
Rerun 278: `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> R0V=<R0> QT=0 [ROWS=...] python3 agrp_unified.py` (≈ 6 s each; c_d 1.451011, R 7, other levers default).
| R₀ | D | b0_A (joint-in-t) | loop QT=0 | loop QT=1 (§2) |
|---|---|---|---|---|
| 200 | 1.36 | 21.42 (19.34) | **0.695** | 0.662 |
| 200 | 1.47 | 28.97 (26.32) | **1.246** | 1.197 |
| 250 | 1.36 | 15.20 (13.65) | **0.319** | 0.301 |
| 250 | 1.47 | 17.99 (16.19) | **0.455** | 0.430 |
| 300 | 1.36 | 12.89 (11.28) | **0.197** | 0.185 |
| 300 | 1.47 | 14.21 (12.75) | **0.259** | 0.244 |
| 250, rows ×1.5 | 1.47 | — | **0.759** | 0.728 |
| 250, rows ×2 | 1.47 | — | 2.165 (fails) | 2.121 |
| 300, rows ×2 | 1.47 | — | **0.572** | 0.551 |
Conclusions unchanged without QT: R₀ 300 passes rows ×2; R₀ 250 passes ×1.5 not ×2; R₀ 200 fails at D 1.47. Same label: float with monotone enclosures, not rigorous; rows IND.

## 3. The structural finding: why unification does not rescue R₀ = 200
- The sup of the loop is attained in the **first output window** [τ₀, τ₀+1] in every run. There ε(s) ≥ ε₀e^{−½}, so the ε-decay factors (EPSOUT, ENTW) are ≈ 1. What is left is the t = 0⁺ constants: LkJ(0) = √2/ρ(0), m₂(0) ≈ c_τ√2/ρ(0), and ent through m₃ ∝ LkJ·D_h.
- **Consequently, the loop at R₀ is a function of ρ(0) = 1 − a(τ₀) to leading order, and no choice of time weight changes it.**
  - A weight e^{θs} multiplies the first window by 1.
  - 269 §3.3 showed that the first-window 1/ρ(0) jump is sharp for window-L² data.
- The unified gain comes entirely from:
  - (i) the κ_j row: past windows empty, future windows at decayed constants; ×1.79;
  - (ii) the pointwise q_e(t): ×1.05.
  Together std → unified is ×1.87 at R₀ 200, D 1.47, and ×1.4–1.6 at R₀ 250–300.
- **The only remaining levers are those that lower a(τ₀) itself.** a_g(ε₀) is 72% of it: the base-chain C_L, Z at ε₀, as in 269 §1.1. The other lever is the rows (Δa).

## 4. Ledger items: closed / superseded / still open
| item | before | now | status |
|---|---|---|---|
| **Loop at R₀ = 200** | 268: 2.15 (fails, rows ≤ 0.45×); 269 L3c: 1.34 (rows ≤ 0.715×) | unified: D 1.36 **0.662**, D 1.40 0.804, D 1.42 0.893, **D 1.452 1.071, D 1.47 1.197** | **OPEN**. Passes for D ≤ 1.42 at stand-in rows. At the R = 200 drag 1.452 it needs true rows ≤ **0.875×** stand-in (≤ 0.805× over the whole interval). POD row measurement (263 §2.1 command) decides |
| 269 L3 "κ_j vs r8b B1" check | REDUCED | derivation §1.4 | **PROVED** |
| window constants: sup_t grid (267 §1.2, Referee R6 +1.7%) | IND | cell enclosure, h-stable | **CLOSED (float with monotone enclosures, not rigorous)**; arb port routine |
| Γ₁ Grönwall (RK4, IND) | IND | cell recurrence | **CLOSED (float with monotone enclosures, not rigorous)** |
| Z-reassembly (265 (v), 267 §2, 268 §3) | piecemeal (Γ_g ×1.28 re-fed by hand) | Γ, Γ_g, b0_A, Z2_00, Z2, Y from one run | **SUPERSEDED**; Y **REDUCED** (four carried summands, as 268) |
| R = 7 reruns: 219 Z2_par | 268 z2.txt (R 7) | reused; already exact-in-s | **CLOSED (arb) given rows** (unchanged) |
| R = 7 reruns: 199 §2 (LkJ + loop), 206 §1 loop, 253 b0_A / Z2_00 | R 6 / frozen / grid | this doc (R 7, unified) | **SUPERSEDED** (loop: float with monotone enclosures, not rigorous, not arb) |
| R = 7 reruns: 205 / 212 ε_ell (c_h at R 7) | OPEN (253 flag 5) | D_h(t) per window is computed here, but the ε_ell formula is not re-evaluated | **OPEN (REDUCED: substitution)** |
| R = 7 reruns: 199 §§1, 3–5, 236 (β/B audit) | D-reruns in 253 | not touched: no ε-time chain | **OPEN** as before (not addressed here) |
| R₀ decision thresholds (268: 250 / 275 / 300 / 400) | loop 250 0.66, 300 0.35 | loop 225 0.65, 250 **0.43**, 300 **0.24** (D 1.47) | minimal at stand-in rows **R₀ ≈ 211** (loop 0.9). **250 passes rows ×1.5 (0.73) and c_d 2.03 (0.54) but not ×2 (2.12)**. **300 passes rows ×2 (0.55)**, so 300 is now the robust choice (268 needed 400). Status as 268: rows IND |
| sup-in-t joint b0_A | — | 3–4% lower | **OPEN** (consumer's norm not checked) |
| QT (pointwise q_e) | — | −4.6% loop | **REDUCED** (r8c reading) |

## 5. Summary
| item | result | status |
|---|---|---|
| unified framework | one profile a(s), one propagator; level 1 already exact in s; κ_j + ε-weighted loop | **PROVED (derivation)**; QT and ENTW REDUCED |
| R₀ 200 loop | 0.662 / 1.071 / 1.197 (D 1.36 / 1.452 / 1.47; QT-conditional). **QT-free: 0.695 / — / 1.246** (§2.3) | **OPEN**: needs rows ≤ 0.875× (D 1.452) or ≤ 0.805× (full interval) |
| R₀ 250 / 300 loop | 0.430 / 0.244 (D 1.47; QT-conditional). **QT-free: 0.455 / 0.259** (§2.3) | CLOSED (float with monotone enclosures, not rigorous) given IND rows |
| Γ, Γ_g, Γ₁, b0_A, Z2_00, Y (R₀ 200, D 1.47) | 1.898, 5.210, 1.545, 27.09, 3.61, 5.087e-7 | arb / float with monotone enclosures (not rigorous); Y REDUCED |
| why no more | the sup is in the first window, where ε has not decayed; the loop ≈ f(1 − a(τ₀)) | structural; the next lever is a_g(ε₀) (base chain) or the rows |

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 269/270 (hostile; reruns at R₀ 200/250/300 × D 1.36/1.47, ≈6 s each)
| item | check | verdict |
|---|---|---|
| §2 table | all six rows reproduced to printed digits (a(τ₀), Γ, Γ_g, Γ₁, sup constants, b0_A, Z2_par/Z2_00/Z2, Y, loop 0.662/1.197/0.301/0.430/0.185/0.244); R₀ 200 D 1.452 = 1.071 not rerun | **CONFIRMED** |
| §1.1 ε(s)=ε₀e^{−s/2} everywhere, one Grönwall | code: a(s)=a_g(ε(s))+Δa(e(s))+d₂, one ρ-propagator feeds Γ₁, Gw, LkJ, n₀, n₁, m₂ | **CONFIRMED** (structure). But the q_e(t), c_τ(t), D_h(t) ε-profile is lever QT = **REDUCED**, and QT is ON in every headline number |
| κ_j sum = ρ_q²; settles 269 L3 | algebra verified (see 269 referee) | **PROVED (derivation)**, conditional on B1's Schur norm being output-centred and t-uniform (asserted, not re-derived from r8b) |
| window convention | 267 l.31: LkJ(t) is for J=[t,t+1] (start). window() sups LkJ, m₂ over starts in [lo, lo+δτ], n₀ over whole span; LkJ is NOT monotone (jumps +0.88 at t=k⁺) but the sup-over-starts handles it | **CONFIRMED** |
| worst window = first | argmax τ−τ₀ = 0.50 in all 6 reruns + 5 extra runs | **CONFIRMED** (empirically, all runs). "loop = f(1−a(τ₀)) to leading order" is a structural reading, not a theorem |
| "directed float" | Cell enclosures are correctly oriented (ρ ↑ ⇒ ρ at cell-left, 1/ρ at earlier window left, left-Riemann ∫ρ, window count right-limit; a, ε at cell-left in m₂/m₃). **But arithmetic is IEEE round-to-nearest (numpy exp, cumsum of 6·10⁴ terms), pad 1+10⁻¹⁰ only on inputs, cS_ uses nu.mid().** "Rounded in the safe direction on each cell" is true of the *discretisation*, not of the floating-point operations | **Label downgrade: CLOSED (monotone enclosure, float; rounding error ~10⁻¹² vs margins ≥10⁻²)** — not rigorous until arb/interval port. Not a numerical risk |
| thresholds | R₀ 210: 0.907, 212: 0.864 ⇒ 0.9 at R₀≈210.3 ("≈211" OK). R₀ 250 ×1.5: 0.728, ×2: 2.121; R₀ 300 ×2: 0.551 | **CONFIRMED** |
| QT-free robustness (new) | QT=0: R₀ 200 1.246, 250 0.455, 300 0.259; 300 ×2 **0.572**; 250 ×1.5 0.759. b0_A QT=0 at 200: 28.97 (vs 27.09) | R₀ 250/300 conclusions **survive without QT**; b0_A 27.09 and loop 1.197 are QT-conditional → quote as REDUCED or use QT=0 values |
| §4 "R₀ 250/300 CLOSED (directed float)" | depends on QT (REDUCED) and ENTW/3.4 weighted Hilbert (CITED) | **overstated** → CLOSED (float, IND rows) with QT=0 numbers; 3.4 still CITED |
| window constants / Γ₁ closed | enclosure logic correct, h 0.0005 stable | **CLOSED (float enclosure)**, arb port pending |
| Z-reassembly superseded | one run produces Γ…Y; four carried summands (+23/303/36.7, b 260) from R₀ 200 | **SUPERSEDED** OK; Y **REDUCED** (carried summands not re-evaluated at 250/300 — they must be) |
| R=7 reruns | 219 reused; 199§2/206/253 superseded (float); 205/212 ε_ell OPEN; 199 §§1,3–5/236 OPEN | **CONFIRMED** as listed |
| joint-in-t b0_A | consumer norm unchecked | **OPEN** (agree) |

**Bottom line.** 270's numbers are reproducible and the κ_j step is sound algebra. Required corrections: (1) "directed float" → float monotone enclosure (not rigorous); (2) headline loop/b0_A use REDUCED QT — report QT=0 (200: 1.246; 300 ×2: 0.572) alongside; (3) Y at R₀ ≠ 200 carries R₀-200 summands. R₀ 200 remains OPEN; R₀ 300 robust at rows ×2 with or without QT.
