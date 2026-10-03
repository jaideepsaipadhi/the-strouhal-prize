# 272 — Chain closeout at core R = 7, D ∈ [1.36, 1.47], R₀ ∈ {200, 250, 300}: ε_ell chain, 199 §§1,3–5 / 236, the four carried Z2 summands, the §3.4 Hilbert step, the X-norm reading, the lower end of D

**Parameters.** ν = 2/65, core (λ₀, R) = (0.98, 7), g = 0.96642 (R₀ 200) / 0.96911 (250) / 0.97090 (300), c_d = 1.451011, C² cut. D at the ends 1.36 and 1.47 (Lemma M, 253). Rows are the 265–270 IND stand-ins: F₀ʳ 0.382, F₁ʳ 0.425, F₀τʳ 0.74, B₀ʳ 1.334.

**Headline convention: QT = 0.** Referee 270 asked for this: the pointwise q_e(t) lever is REDUCED, so the headline numbers do not use it. The QT = 1 numbers are in `run_all.txt`; they are 1–6% lower.

**Scripts** (scratchpad `a272/`, OMP_NUM_THREADS=1, each run < 30 s):

| script | what it does | run |
|---|---|---|
| `chain272.py` | Wraps `re65/agrp_unified.py` (exec, unchanged). Computes c_h, the m₃ split, the ε_ell coefficients, D_L, Γ_win (exact Grönwall), the Neumann defect, and the r8b quadratic Z2_def. Each is computed for two constant sets: (i) the 253 frozen r8c set, (ii) the 270 unified folded set. | `PPL_NU=0.03076923076923077 PPL_D=<D> R0V=<R0> QT=0 python3 chain272.py`; all 12 cases: `bash runall.sh > run_all.txt` |
| `comp272.py` | 247's `comp247.py` with R₀, D, Z2_par and the core base passed by env. Runs (t, t₂) = (1, 1). | `R0V= DD= Z2P= BASE23= python3 comp272.py` |
| `a199_272.py` | 199 §§1, 3–5. The cutoff moves to [R−3, R] (env RC). c uses R₀^{−½}. The D interval is an arb union. | `PPL_D=1.36,1.47 R0V= RC=7 python3 a199_272.py` |
| `arb236_272.py` | 236 with env R₀ and C_mv. | `PPL_D=1.47 R0V= CMV=9.0005 python3 arb236_272.py` → `out236.txt` |
| `cdphi.py` | Item 4. Float, IND, Hermite Galerkin in H. | `python3 cdphi.py` |
| `d3cert65.py` | POD only, see §2.3. | — |

**Arithmetic.**
- Everything that came from 253/268/270 is arb.
- The assembly in `chain272.py` is float on arb upper bounds, the same class as 270. Label: **CLOSED (float on arb inputs)**.
- Planning rows are marked where they are used.

## 1. R = 7 / D / R₀ reruns

### 1.1 ε_ell chain (205 → 212 → 218 → 227). Status: coefficients **CLOSED (float on arb inputs)**; ε_ell and the Neumann defect **REDUCED**; **the R₀ = 200 Neumann step fails with the current constants**

Formulas (unchanged from 212/218/227):
- D_h = D_τ + c_h D, with c_h = (ε₀/2)(C_L̃/q_L·LkJ + Z n₀) + (ε₀²/2)(C_L̃²/q_L²·LkJ + Z T̃ n₀/q_e).
  **c_h is the "1.0365-type" coefficient**: 1.0365 at Re 50, 1.2346 in 212.
- m₃ = αD + βD_τ, with β = ((1+a)LkJ + 1)/q_e and α = βc_h + ε₀T̃(1.5m₂ + n₀/4)/q_e.
- ε_ell = (ν/R₀)[(1+c₄+c₄β)D_τ + ((1+c₄)c_h + 1 + c₄α)D + (1+2c₂+c₄)D_L + T_x], with c₂ = √3 and c₄ = √360/4.
- D_L = 2.5D̂ (data row, IND) + ε₀[C_LT(m₃ + D_h) + c_G LkJ D] + D_L^quad. Here C_LT = 1.44877 (arb) and c_G = 1.14 (IND). D_L^quad is 227 §2.4 with the planning C_q and ‖q‖_e = 1.
- T_x = (1 + 2(t + c_h))^{½}, with t = D_τ/D̂.

**Γ_win, recomputed.** The value 1.8364 in use came from 205. It was computed at gap 0.9078, ε₀ 0.155, with no M[f_r] fold, and with prefactor 1/(1−ε₀T̄) only.
- Here it is recomputed by the exact-Grönwall window sum of 205 L1: μ(τ) = εc₂ − g(1−k)/(1+εF₀/A) is decreasing in τ, cells use left-end values (upper bounds), h = 0.01, tail frozen.
- The fold rows are included, and the prefactor is Γ's (1+ε₀T̃)/(1−ε₀T̃)·√((1+e₀F₀)/(1−e₀F₀)). That prefactor is needed because the forcing enters as (I−εT̃)S̃.
- The grid sup over t is IND-level, as in 205.

Main table (unified folded constants; frozen 253 set in brackets):

| R₀ | D | a(τ₀) | c_h | m₃ = αD + βD_τ | ε_ell coefficients (D_τ ; D ; D_L) | Γ_win (205 convention) | Neumann at t = 1: planning quad / quad dropped | **Neumann < 1 iff t <** (quad / no quad) |
|---|---|---|---|---|---|---|---|---|
| 200 | 1.36 | 0.765 | 1.385 [1.062] | 30.99 + 15.66 [16.98 + 10.17] | 1.231e-2 ; 2.399e-2 ; 1.417e-3 | 2.539 (1.963) | 0.554 / 0.146 | **5.13 / 20.1** [9.87 / 31.1] |
| 200 | 1.47 | 0.829 | **2.079** [1.439] | 61.58 + 22.46 [27.37 + 12.92] | 1.727e-2 ; 4.693e-2 ; 1.417e-3 | 2.747 (2.089) | **0.966** / 0.276 | **1.21 / 11.4** [5.82 / 21.7] |
| 250 | 1.36 | 0.661 | 0.850 [0.743] | 14.06 + 10.33 | 6.737e-3 ; 8.929e-3 ; 1.133e-3 | 2.257 | 0.218 / 0.058 | 17.3 / 45.8 |
| 250 | 1.47 | 0.714 | 1.108 [0.941] | 21.17 + 12.64 | 8.085e-3 ; 1.327e-2 ; 1.133e-3 | 2.412 | 0.298 / 0.083 | **12.3 / 34.2** [17.5 / 45.9] |
| 300 | 1.36 | 0.589 | 0.640 [0.582] | 8.98 + 8.21 | 4.584e-3 ; 4.847e-3 ; 9.44e-4 | 2.078 | 0.120 / 0.033 | 32.4 / 76.2 |
| 300 | 1.47 | 0.634 | 0.780 [0.713] | 12.17 + 9.49 | 5.207e-3 ; 6.481e-3 ; 9.44e-4 | 2.202 | 0.151 / 0.042 | **25.9 / 61.6** [32.0 / 74.8] |

Readings:
- **The ε_ell chain had never been run on the folded constants.**
  - 212's c_h = 1.2346 and m₃ = 20.77 + 11.25 came from the 199 frozen R = 6, D = 1.3635 set.
  - At R₀ 200, D 1.47, the constants the loop actually uses (a(τ₀) 0.829, LkJ 8.29, m₂ 24.8) give c_h = 2.08 and m₃ = 61.6 + 22.5.
  - Validation: the frozen R = 7, D 1.47 column gives c_h 1.439, m₃ 40.29 and Z2_def 25.68. 253 has 1.5223 / 41.40 / 26.35 from its arb **interval** run, which carries dependency inflation. The point values agree to ≤ 3% on m₃ and Z2_def.
- **Γ_win is 2.2–2.75, not 1.8364.**
  - With 205's own convention (prefactor 1/(1−ε₀T̄) only) it is 1.68–2.09.
  - The fold adds about 18%. The (1+ε₀T̃) forcing factor adds about 28%.
  - Check: no fold, D 1.3635 gives 1.713 (205 convention). That is consistent with 205's 1.8364 at the smaller gap 0.9078.
- **R₀ = 200, D 1.47.**
  - Even at the unsupported convention t = 1, the Neumann defect is 0.97 with the planning quadratic row. The threshold is t < 1.2, against the IND t ≈ 8–35 (218).
  - Without the quadratic row the threshold is t < 11.4.
  - **So the k₁ Neumann step at R₀ 200 is OPEN / failing at IND rows.** The failure has the same cause as the loop: a(τ₀) → 0.83.
- **R₀ = 300, D 1.47.**
  - The threshold is t < 25.9 with the planning quadratic row and t < 61.6 without it.
  - The IND t ≈ 8.5 (r 10–20) passes. The IND t ≈ 31–35 (r 20–60) passes only without the quadratic row.
- The 227 normalisation caveat (the quadratic row scales with ‖q‖_e ≥ 3.62) is unchanged and still binding. The quad columns are per ‖q‖_e = 1 and are not bounds.
- Status:
  - c_h, α, β, the coefficients and Γ_win: **CLOSED (float on arb inputs; Γ_win grid IND)**.
  - ε_ell and the Neumann defect: **REDUCED**. The open rows are D_τ (POD), D_L data 2.5 (IND), c_G (IND) and C_q (planning, ‖q‖_e unit OPEN).

### 1.2 199 §§1, 3, 4, 5 at R = 7 and across R₀. Status: **CLOSED (arb)**, with the input caveats of 199/236

| item | R₀ 200 | R₀ 250 | R₀ 300 | change vs 199/253 |
|---|---|---|---|---|
| §1 C_mv (ψ = cos² ramp on [R−3, R] = [4, 7]) | **sharp 9.0004 / crude 9.7724** | same | same | was 8.4654 / 9.2283 on [3, 6]. The Duhamel sum 1.70854 is unchanged; the drift sup becomes (η/2)(π/6)\|sin\| on [4, 7] = 1.46116 (sharp) and (7/2)(π/6) (crude) |
| §3 global-L² factor | 1.2577666 | same | same | none (independent of ν, D, R₀) |
| §4 off-wake rate a/√(νR₀), net 2β − rate | 6.3692, 19.6308 | 5.6968, 20.3032 | 5.2004, 20.7996 | rate falls as R₀^{−½} |
| §4 skew max exponent (incl. log M² = 16) | −117.94 | −120.63 | −122.47 | more negative |
| §5 c = R₀^{−½}(1.931 + 2.007 + C_τ), C_τ 2.041 (199 convention) | 0.4228 | 0.3782 | 0.3452 | ∝ R₀^{−½} |
| §5 η_b argmin; b0 factor e^{0.2η²}·C_mv·Mf, D ∈ [1.36, 1.47] (arb union) | 5.589; **≤ 2.2e4** (C_mv crude: 2.4e4) | 5.503; ≤ 1.8e4 | 5.441; ≤ 1.5e4 | 253: 2.05e4 at C_mv 8.465. C_mv R 7 adds 6% |

- The 248 referee's plateau caveat still applies: the cutoff plateau |η| ≤ R − 3 = 4 does not reach η_b ≈ 5.5–6.3. The **C_mv(η_b)**-dependent version (205 (ii): 8.6–11.5) remains the correct object for B.
- It enters only B, the a-posteriori Gaussian row. B is not in the NK norm (212 §1.5).

### 1.3 236 (β audit / B) at C_mv = 9.0005 (R 7), D = 1.47 (margin decreasing in D, so this is the worst case). Status: **CLOSED (arb)** relative to its decimal inputs; nothing flips

| R₀ | E_max | ln B threshold (√2 cell) | B, ln B at δ_p 2.51 | B at δ_p 33.4 | **worst exponent** (δ_p 64.1, √2 cell) |
|---|---|---|---|---|---|
| 200 | −135.520 | 58.567 | 1.152e5 / 11.65 | 2.63e14 | **−6.81** (236 at C_mv 8.465: −6.93) |
| 250 | −138.212 | 59.914 | 8.17e4 / 11.31 | 6.99e13 | −13.12 |
| 300 | −140.050 | 60.832 | 6.73e4 / 11.12 | 4.66e13 | −15.77 |

- η_b is held at 228's R₀ 200 optima, so the R₀ 250/300 values are conservative.
- The δ_p labels are still per-‖q‖_e (Referee 234–237 caveat, ≈ +7 shift). Every row passes.

## 2. The four carried Z2 summands at R₀ = 200 / 250 / 300. Status: **REDUCED** (each re-evaluated; each keeps its own status)

### 2.1 What each summand is (traced to its source)
| summand in 270 | source | what it depends on | re-evaluation here |
|---|---|---|---|
| "+23" | A_ROUND4 l.1493: Z2_k0 ≤ Z2_00 (2.36) + Z2_def (17.4) × 1.2. It is the Re-50 core bilinear constant, **not** the 𝔈_k ∇∇Ψ entry of round 23, which is also "23". 270 adds (Z2_00 − 2.470), so its Z2_def part is 20.53 | the r8b quadratic BS defect Z2_def = 2(Q_u + Q_v)/√R₀. It uses the window constants, m₃, D_h, ρ_q and √(ν/R₀) | `chain272.py` z2def: the r8b formula on the unified sup constants (std ρ_q at r = min(g(1−a), 0.45)). This is conservative against the κ_j form, which is ×1.4–1.9 lower |
| 303 | 247 §1.4, ΔZ2 tail [6, 57] at t = t₂ = 1 | Z2_par, ε₀ (m, c₁), c_φ = √(R₀ν), R₀ (weights, ramp) | `comp272.py` |
| 36.7 | 235 §3.2: ((1+κ)² − 1)·23, with κ = m = 2ε₀J_a/√π | ε₀ and the base "23" | base := fresh Z2_00 + Z2_def |
| b = 260 | A_ROUND4 round 24: D3 k = 2 inverse, "245–276" (R 100 → 200), certified at Re 47.86 | R (log growth, +31 per doubling), Re, Ω | §2.3 |

### 2.2 Numbers (QT = 0, unified constants)
| R₀ | D | Z2_par (268) | Z2_00 | **Z2_def** (was 20.53) | **tail** (was 303) | κ | **core** (was 36.7) | **Z2** (270) |
|---|---|---|---|---|---|---|---|---|
| 200 | 1.36 | 1483.2 | 2.852 | 38.90 | 316.2 | 0.610 | 66.4 | **1907.6** (1846.3) |
| 200 | 1.47 | 1526.4 | 3.856 | **98.71** | 351.8 | 0.659 | **179.7** | **2160.5** (1890.5) |
| 250 | 1.36 | 1398.8 | 1.810 | 11.02 | 261.6 | 0.545 | 17.8 | **1691.0** (1760.8) |
| 250 | 1.47 | 1433.8 | 2.142 | 18.02 | 289.9 | 0.589 | 30.8 | **1774.7** (1796.2) |
| 300 | 1.36 | 1342.8 | 1.402 | 5.51 | 225.0 | 0.498 | 8.6 | **1583.3** (1704.4) |
| 300 | 1.47 | 1372.6 | 1.545 | 7.47 | 248.6 | 0.538 | 12.3 | **1642.5** (1734.4) |

- **R₀ = 200 got worse by 14%.** Z2_def grows like (window constants)² ≈ (1−a(τ₀))^{−2}, and the core scales with that base.
- **R₀ = 250 and 300 got better by 1–5%.** The carried R₀-200 summands were pessimistic there.
- The tail uses Z2_par as its scale and (t, t₂) = (1, 1), which are rows (POD). The t dependence follows 247's table: +22% at (2.5, 2.5) and +96% at (8.5, 8.5), times the same factor.

### 2.3 b and the final Y requirement: Y ≤ (1−Z1)²(1−η)/(4·Z2·b), worst case D = 1.47
| R₀ | Z2 | Y at b = 260 (as carried) | b(R₀) from D3 data | **Y at b(R₀)** | 270 (carried) |
|---|---|---|---|---|---|
| 200 | 2160.5 | 4.45e-7 | **276** (D3 certified at R 200; 260 was below the certified range 245–276) | **4.19e-7** | 5.09e-7 |
| 250 | 1774.7 | 5.42e-7 | ≈ 286 (log extrapolation of 245 → 276, IND) | **4.93e-7** | 5.35e-7 |
| 300 | 1642.5 | 5.85e-7 | ≈ 294 (same, IND) | **5.18e-7** | 5.54e-7 |
| (D 1.36) 200 / 250 / 300 | 1907.6 / 1691.0 / 1583.3 | 5.04 / 5.69 / 6.07e-7 | 276 / 286 / 294 | 4.75 / 5.17 / 5.37e-7 | — |

- Against C3's Y_int ≈ 3.3e-7 (a stand-in), the pass condition (1−Z1)²(1−η)/K_tr ≥ 3.3e-7/Y is:
  - R₀ 200: ≥ 0.79 (K_tr ≤ 1.27);
  - R₀ 250: ≥ 0.67 (K_tr ≤ 1.49);
  - R₀ 300: ≥ 0.64 (K_tr ≤ 1.57).
- **b is certified only at Re 47.86 and R ≤ 200.** The Re-65 b(R₀) is **POD**:
  - `OMP_NUM_THREADS=16 RE=<Re in d5fast's convention> OM=<Ω in d5fast units> python3 a272/d3cert65.py 200,250,300 <Nt>`.
  - `d3cert65.py` is d3cert.py with env Re and Ω. The R 200 job used Re 47.86 and Ω 0.3696; set both from the Re-65 orbit, whose St ≈ 0.145.
- **Flag (not added).** The k ≠ 0 𝔈_k ∇∇Ψ entry (A_ROUND4 round 23; the erratum raised it from 23 to ≈ 75 at Re 50) evaluates at Re 65 to √2(1.5/√(4πν) + ‖H‖₁/(2πν√R₀)) + ≈2 ≈ **86 / 78 / 72** (R₀ 200/250/300; ‖H‖₁ ≈ 1/(νΩ²) with Ω = πSt = 0.4555). This is planning only.
  - It is a k = 1 row entry. It enters Y only if the NK Z2 is taken as a single scalar over all blocks rather than per row.
  - If it does: Z2 +4–5%. **OPEN** (which Z2 norm the NK uses).
- Status:
  - Z2_def: CLOSED (float on arb inputs; std ρ_q form).
  - Tail: CLOSED (IND) given (t, t₂).
  - Core: REDUCED (ball scaling).
  - b(R₀ > 200) and Re 65: POD.
  - **Y: REDUCED.**

## 3. The "3.4" in 270 (QT step / ENTW). Status: **the Hilbert constants are PROVED, and no weighted constant is used**; the ENTW formula needs one correction (0 numerical effect); two residual items stay OPEN

**What "3.4" is.** It is A_ROUND4's **section (3.4)** (l.548–562, entrainment/displacement), not a constant 3.4. The chain of rulings:
- A_ROUND4 l.963 and l.1014: "the weighted Hilbert constant is CITED".
- l.1342: under a power weight the sharp norm is tan(π(1+α)/4).
- l.1345–1348, l.1363 (Round 10) and l.1433 (referee 11): these remove it, as follows.
  - **Du** uses the unweighted Hilbert transform.
  - **Dv** uses the rank-one commutator.
  - The window weight is avoided by the global-L² route, which costs the factor 1.25777.

The proof, as used by agrp_unified (`ent_out = e₀·FE·(CU·U + CV·V)`, outside the κ_j Schur row):
1. σ := Q′ = √ν x^{−1}Φ_τ, with Φ_τ = 2ε(τ)(∫Gf_τ − ½∫Gf) pointwise in τ.
   - |∫Gh| = |∫F₀φ| ≤ ‖F₀e^{−η²/4}‖_H‖φ‖_H, with F₀ = √π erf(η/2).
   - ‖F₀e^{−η²/4}‖²_H = π∫e^{−η²/4}erf²(η/2)dη = π·2√π/3, from d(erf³)/du = (6/√π)e^{−u²}erf².
   - So the constant is **1.9267** (= `Gerf`), in closed form.
2. **Du** = ½x^{½}Hσ, with dτ = dx/x.
   - ‖Du‖²_{L²dτ} = ¼‖Hσ‖²_{L²dx}.
   - ‖H‖_{L²→L²} = 1 (Plancherel, |−i sgn ξ| = 1): exact, no weight.
   - Then ¼‖σ‖²_{dx} = ¼ν∫x^{−1}Φ_τ²dτ ≤ (ν/4R₀)‖Φ_τ‖²_{L²τ}.
3. **Dv** = −(η/2)x^{3/2}Hσ′.
   - ‖Dv/η‖²_{dτ} = ¼‖xHσ′‖²_{dx}.
   - [x, H]g = (1/π)∫g (an elementary kernel identity), so xHσ′ = H(xσ′) when ∫σ′ = 0.
   - xσ′ = √ν x^{−1}(Φ_ττ − Φ_τ), which gives ≤ (ν/4R₀)‖Φ_ττ − Φ_τ‖². **Norm 1, no weighted constant.**
4. **Window sum.** Σ_j ‖Φ‖²_{J_j} ≤ Σ_j ε(τ_j)²X_j² ≤ ε₀²(sup_j X_j)²Σ_j e^{−j} gives FE = (1 − e^{−1})^{−½} = 1.2577666.
   - The output pairing ε(x) ≤ ε(left end of J_τ) is pointwise (A_ROUND4 3.2).

**Correction to ENTW (270 §1.4).**
- As coded, W_u = sup_J (ε(J)/ε₀)U_J is multiplied by FE. That is **not** a valid bound in general: Σ_j (ε_jU_j)² ≤ ε₀²·W_u²·(number of windows) diverges.
- The valid ε-weighted form is ε₀(Σ_j e^{−j}U_j²)^{½} ≤ ε₀·FE·sup_j U_j.
- In every run the inputs peak in the first window (270: "ENTW gain 0"), so W_u = sup U and the printed numbers are **unchanged**. The lever must be recoded as the Σ form, or dropped.

**Still OPEN (not Hilbert-constant items).**
- (a) Dv needs σ extended through the interior with ∫σ′ = 0 and xσ′ ∈ L². A zero extension puts a δ at R₀. The extension is interior/glue data (A_ROUND4 l.556).
- (b) Du's O(η√(ν/x)·log) Poisson correction is frozen-coefficient only (item (iv), "NOT rigorous", l.960). It is ≤ 2.1e-4·(…) at Re 50.
- QT itself (the pointwise-in-τ reading of (I − εT̃) in r8c) is a separate lever. It remains **REDUCED**, so the QT = 0 numbers are the headline here.

## 4. Is the level-2 X norm the pure OU norm? Status: **CONFIRMED: X = ‖L_φk‖_w, so c_d = 1.451, not 2.03**; **NEW: the φ → k conversion of M[f_r] is missing, +3.3% (IND)**

**Evidence from the chain's definitions.**
| where | what it shows |
|---|---|
| A_ROUND4 l.101–105, 213 (r8c level-2 derivation) | k = (I−εT₀)f solves k_τ = Lk + R with L the **pure OU** operator. R = εLT₀f + ε(T₀/2 − G)f + g is bounded by ‖R‖ ≤ a‖Lk‖ + ‖g‖. The εT̃ enters only through a: ‖εLT₀f‖ ≤ ε(C_L + εl)‖Lk‖/(1 − εC_L) |
| agrp_r8c_Dint.py l.249 (`gammas`) | a_g = ε₀[(C_L + ε₀l)/(1 − ε₀C_L) + Z/(g(1 − ε₀T))] is a ratio **to ‖Lk‖** |
| agrp_r8c_Dint.py l.278–279 | d₂ = 2(ν/R₀)((1+a_g) + s1g + 1/g)²/g. It uses s1g = (1/g + 1/g²)^{½} = c_d(g) = 1.451011 as the bound ‖k′‖ ≤ s1g‖Lk‖ with the same pure ‖Lk‖ |
| 265 §3 / agrp_unified l.44–51 | a(s) = a_g(ε) + Δa + d₂ is a single relative coefficient. Adding them is consistent only if all three are ratios to the same X; a_g's is pure OU |

Conclusion: 263's "L_c = OU + εT̃" is notation for the **equation**. The **norm** X is ‖L_φk‖_w. The 266 "2.03" reading (X ⊃ εT̃) is not the chain's. **c_d = 1.451011 CLOSED (arb)** as the constant sup‖k′‖/‖L_φk‖.

**What was missed (new).**
- M[f₀]k₁ acts on the **unrepaired** unknown k₁ (= φ in the φ-variable; A_ROUND4 l.1807–1808). The k-equation receives e^{−τ/2}M_r φ, with φ = (I − εT̃)^{−1}k.
- So the fold needs:
  - c_d^φ := sup‖φ′‖/‖L_φk‖ in place of ‖k′‖/‖L_φk‖;
  - c₀^φ := sup‖φ‖/‖L_φk‖ in place of ‖k‖/‖L_φk‖ ≤ 1/g.
- IND computation (`cdphi.py`, H = L²(e^{η²/4})):
  - basis G⁽ⁿ⁾ with n odd ≥ 3 (flux-free);
  - T̃φ = Gφ − G″∂^{−2}φ, differentiated exactly;
  - converged at n_max 21/31/41 to 4 digits.

| ε | 0 | 0.1270 (R₀ 300, D 1.36) | 0.1365 (300, 1.47) | 0.1495 (250, 1.47) | 0.1547 (200, 1.36) | 0.1672 (200, 1.47) |
|---|---|---|---|---|---|---|
| c_d^φ (H) | 1.4142 = √2 ✓ | 1.4483 | 1.4511 | 1.4549 | 1.4565 | **1.4603** |
| c₀^φ (H) | 1.0000 | 1.0238 | 1.0257 | 1.0284 | 1.0294 | **1.0320** |

- The factor is ≤ 1.033, about **1/40 of the 1.40 in the 2.03 reading**. The sup stays at the G‴ mode, where T̃ is small.
- Loop at D 1.47, QT = 0, with c_d 1.451 × 1.0326 = 1.4985 and F₀ʳ, F₁ʳ × 1.032 (c₀^φ on the zero-order piece):

| R₀ | 200 | 250 | 300 |
|---|---|---|---|
| loop (was, QT = 0) | 1.317 (1.246) | 0.467 (0.455) | 0.264 (0.259) |
| b0_A | 30.03 (28.97) | 18.33 | 14.40 |

- Status:
  - X = pure OU: **CONFIRMED** (script and derivation level).
  - c_d = 1.451 for ‖k′‖/‖L_φk‖: **CLOSED (arb)**.
  - The φ → k factor: **REDUCED** (the H value is IND; the w-weighted arb version is routine, same `config` machinery). The effect is +2.5% on the loop, and no verdict changes.

## 5. Does any row need a lower bound on D? Status: **NO** (PROVED by Lemma M plus the case list below), with one definitional condition

- **Monotone increasing in D** (Lemma M, 253 §2.2; every column of §1–§2 here increases from 1.36 to 1.47):
  - Γ, Γ_g, a_g, Δa, a(τ₀), Γ₁, Gw, n₀, n₁, LkJ, m₂, m₃, c_h, the ε_ell coefficients, Γ_win, b0_A, Z2_par, Z2_00, Z2_def, the f_σ tail/core (through m, c₁ ∝ ε₀), and the loop.
  - For these the lower end is **irrelevant**: the bound at 1.47 holds for every D ≤ 1.47, including D < 1.36.
- **Rows that decrease in D.** Each was checked; the worst case is still at the top.

| row | dependence | worst end |
|---|---|---|
| 199 §5 / 236 margin m(η) = … − βA√ν·ηe^{−η²/4} − c | decreasing in D (B increasing) | 1.47 |
| r8b B2 gap caps (δ = m/(2πR₀) drift) | non-increasing in ε₀ (253 §2.2) | 1.47 |
| q_e = 1 − ε₀T̃, 1 − ε₀C_T̃ > ½ thresholds, κ = 1 + e^{−τ/2}f > 0 | decreasing in D | 1.47 |
| **flux border** (A1 row [l, 1], 𝔒 has unit flux) | coefficient 1, independent of D; the D column is ∂/∂A (A G) = G, not ∝ D | none |
| 218 "D̂ = 0.37656‖q‖_e ≥ D" and t = D_τ/D̂ | this D is the **data norm** ‖S̃‖_J, not the drag (notation clash). It is not a requirement on the drag | none |
| 256 "E₀ ≤ 20F₀ (F₀ ≥ 2.58)" | a convenience form. The actual condition is εβ∂_τd ≤ 1.14E₀ ≪ m₀ (92.7), an **upper** bound on E₀ | none |
| margins in the unified loop / Neumann (1 − loop, 1 − ε_ell·Γ_win) | increasing constants, so the margins decrease in D | 1.47 |

- **δD_R (254).** The deficit momentum at R₀ is D − δD_R. That is ≈ D − 0.028 (IND), so it may fall below 1.36. By the first bullet this is harmless for every bound.
- **The one condition (definitional, not a bound).**
  - The amplitude A inside the core's M[AG] must be the same A used to define f_r := f₀ − AG, and the rows F₀ʳ, F₁ʳ, F₀τʳ, B₀ʳ must be measured with that A.
  - If A is taken from the drag while the momentum is D − δD_R, then f_r contains −(δD_R/√(4πν))G, i.e. ≈ +0.045 in F₀ʳ (+12% of the 0.382 stand-in).
  - This is a row-definition item for the POD row job (263 §2.1). It is not a lower bound on D.
- Conclusion: group A can quote **D ∈ (0, 1.47]**. The certificate needs only an **upper** enclosure D̄ + r_D ≤ 1.47, plus the A-consistency of the f_r rows.

## 6. Summary
| item | result | status |
|---|---|---|
| 1 ε_ell chain at R 7 / D / R₀ | c_h 2.08 / 1.11 / 0.78 (R₀ 200/250/300, D 1.47, folded; 212's 1.2346 is stale). Γ_win 2.75 / 2.41 / 2.20 (not 1.8364). Neumann < 1 iff t < 1.2 / 12.3 / 25.9 (planning quad), 11.4 / 34.2 / 61.6 (no quad) | coefficients CLOSED (float on arb); Neumann **REDUCED**; **R₀ 200: fails at IND rows** |
| 1 199 §§1,3–5 | C_mv(R 7) 9.0004 sharp; b0 factor ≤ 2.2e4 / 1.8e4 / 1.5e4; skew −117.9 / −120.6 / −122.5; off-wake net 19.6 / 20.3 / 20.8 | CLOSED (arb) |
| 1 236 | worst exponent −6.81 / −13.1 / −15.8 (< 0) at C_mv 9.0, D 1.47 | CLOSED (arb) relative to inputs |
| 2 carried summands | Z2_def 98.7 / 18.0 / 7.5 (was 20.5); tail 352 / 290 / 249 (was 303); core 180 / 31 / 12 (was 36.7); b 276 (certified R 200; 260 was low) / ≈286 / ≈294 (IND, Re 47.86) | REDUCED (b POD at Re 65 and R₀ > 200) |
| 2 Y (D 1.47, QT 0) | **Y ≤ 4.19e-7 / 4.93e-7 / 5.18e-7·(1−Z1)²(1−η)** (b = 276/286/294); 4.45 / 5.42 / 5.85e-7 at b 260 | REDUCED |
| 3 "3.4" | a section number, not a constant. H norm 1 (Du) + rank-one [x, H] (Dv) + 1.9267 (closed form) + FE 1.25777: PROVED. ENTW formula must be the Σ_j e^{−j}U_j² form (0 effect). σ interior extension and the Poisson-log (iv) stay OPEN | PROVED / OPEN as listed |
| 4 X norm | pure OU, so c_d = 1.451 (2.03 rejected). New φ → k factor ≤ 1.033 (IND H); loop 1.317 / 0.467 / 0.264 | CONFIRMED; factor REDUCED |
| 5 lower D | none needed; decreasing rows are worst at 1.47; flux border independent of D; A-consistency of the f_r rows required | PROVED (monotonicity + case list) |

**Net effect on the R₀ decision.**
- R₀ = 200 is now out on **three** independent items at stand-in rows: loop 1.25–1.32, the Neumann threshold t < 1.2, and Y −18% vs 270.
- R₀ = 300 passes all three: loop 0.26, t < 26 (planning quad), Y 5.2e-7. It is the working choice.
- R₀ = 250 passes, with thinner Neumann room: t < 12.3.

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 272 (hostile; reruns chain272 R₀ 200/250 D 1.47 QT 0, cdphi.py, ≈1 min total)
| # | check | finding |
|---|---|---|
| R1 | Neumann threshold t < 1.2 / 12.3 / 25.9 | **Reproduced**: 1.21 (no quad 11.40), 12.25 (34.21), 25.91 (61.60; run_all). c_h 2.0794 / 1.1078, m₃ 61.58D + 22.46D_τ, Γ_win 2.7468 / 2.4118 reproduced. R₀ 200 failure stands, but note it is at the *planning* quad row (per ‖q‖_e = 1, not a bound, and ‖q‖_e ≥ 3.62 makes it worse) — so "fails" is the honest reading, "t < 11.4" is not a fallback. |
| R2 | Z2 summands / Y | Arithmetic checked: 1526.4 + 3.856 + 98.71 + 351.8 + 179.7 = 2160.5; core = ((1.659)² − 1)(102.57) = 179.7; Y = 1/(4·Z2·b): 4.45e-7 @260, ×260/276 = 4.19e-7, 4.93e-7, 5.17–5.18e-7 ✓. b(250/300) is a log extrapolation at Re 47.86 (IND) — Y at R₀ 250/300 is IND×REDUCED, not REDUCED alone. |
| R3 | "3.4" | **Confirmed**: A_ROUND4 l.545–562 is section (3.4) (Du/Dv Hilbert bounds, "EXACT with no weight loss"). Not a constant. 1.9267² = 2π^{3/2}/3 ✓. [x,H]g = (1/π)∫g correct (sign convention-dependent, irrelevant under ∫σ′ = 0). ENTW Σ-form correction is right; the recode is still owed. |
| R4 | X = pure OU; φ → k factor | Derivation chain (a_g, d₂, s1g as ratios to ‖Lk‖) consistent; accept CONFIRMED. cdphi reproduced exactly (1.4603 / 1.0320 at ε 0.1672, n_max-stable). Objection: computed in H = L²(e^{η²/4}), the loop uses the w-weight — factor is IND, and the claim "≤ 1.033" is a statement about H only. Loop 1.317 / 0.467 / 0.264: not independently rerun (patched constants not scripted as a flag); reasonable given ×1.0326 on c_d and ×1.032 on F rows. **Request**: make the φ-factor an env flag in agrp_unified so the 1.317 row is reproducible. |
| R5 | lower bound on D | Accept NO, conditional on Lemma M monotonicity holding on the *extended* range D < 1.36 (Lemma M was proved on [1.36,1.47]; monotone-in-D formulas are explicit, so extension is routine but should be stated). A-consistency condition correctly identified. |
Verdict: numbers reproduce; statuses honest. R₀ 200 out; R₀ 300 working choice stands. Owed: ENTW recode, φ-factor flag + w-weighted version, Lemma M range statement.
