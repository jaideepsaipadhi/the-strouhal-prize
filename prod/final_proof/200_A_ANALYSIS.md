# 200. Theorem A items (A-ii), (A-iv), (A-v); referee-17 uncapped-W caveat; E_int back-reaction sharpened

Parameters: Re = 65 on the diameter, ν = 2/65 = 0.030769, D = 1.3635, R₀ = 200, A = D/√(4πν) = 2.1928, ε₀ = A R₀^{-1/2} = 0.15505.
Scripts (scratchpad `a200/`, all < 2 min): `gg.py` (Γ_g(gap), formula R3.3 of agrp_gamma_table), `z2.py` (Z2_par continuum),
`gi.py` (Γ_int), `herm.py` (sympy identity + Hermite constants), `slice.py` (∂₁Φ slice lemma, scipy), `cbs2.py` (back-reaction, numpy).
Check: `gg.py` at Re = 50 gives Γ_g(0.1) = 25.20, which matches referee 16's 25.3. `cbs2.py` reproduces r8b's C_BS: 0.2691 on the
grid, against 0.2706 in r8b.

## 1. (A-ii) Z2_par at Re = 65. Status: **OPEN** (numbers recomputed; the residual in group A's norm is not available)
Source bound |M[f_c]f_c| ≤ 2c_φ a², with a² = (1+νη²/2)^{-1} (**uncapped** W) and c_φ = √(R₀ν) = 2.4807 (Re 50: 2.83).
Z2_par = 2Γ_g(gap)·R₀^{-1/2}·(∫_6^{η_max}(2c_φa²)²η^{γ₂}dη)^{1/2}, with γ₂ = 3 + 4·gap. The exact a² is used in place of referee 16's
asymptotic 1/(0.02η²) (−13%). η_max = 57 is the skew-kill end from referee 198.

| gap | Γ_g (Re 65) | norm (η_max 57 / 70) | **Z2_par (57)** | Z2_par (70) |
|---|---|---|---|---|
| 0.10 | 25.72 | 739 / 809 | **2.69e3** | 2.94e3 |
| 0.15 | 19.02 | 1032 / 1146 | 2.78e3 | 3.08e3 |
| 0.20 | 15.37 | 1448 / 1633 | 3.15e3 | 3.55e3 |
| 0.30 | 11.34 | 2891 / 3370 | 4.64e3 | 5.41e3 |
The optimum is still gap ≈ 0.1 and the curve is flat, because of the decay collision (referee 17b). No analytic lever exists
inside the present X_0: a ∝ η^{-1} is the exact X-row envelope, and Z2 is a Lipschitz constant over the ball.
Residual requirement, Y ≤ (1−Z1)²(1−η)/(4 Z2 b), with Z2 = 2.69e3 + 23:

| architecture | b | Y_max at Z1 = 0 | at Z1 = 0.3 |
|---|---|---|---|
| Neumann glue: b0 = b0_A·loop inflation = 18.37·3.76 | 69 | 1.34e-6 | 6.6e-7 |
| DtN (round 24): b_max (k = 2) | 260 | **3.55e-7·(1−η)** | 1.74e-7·(1−η) |
**What remains:** the continuum residual Y in group A's own norm (an orbit output; C3's φ-strip estimate is 3.3e-7). Under the DtN
architecture this fails at Z1 ≥ 0.05. The target is Y ≲ 1.5e-7, or b_{k≥2} must be reduced.

## 2. (a) Referee-17 caveat: uncapped W on the k = 0 X rows. Status: **CLOSED for the chain constants; conversion factor explicit; ASM adoption OPEN**
Every group-A constant that enters Theorem A was already derived with the **uncapped** W (W² = (1+r)(1+r−x₁)):

| constant | weight actually used | valid with uncapped W? |
|---|---|---|
| a(η) = (1+νη²/2)^{-1/2}, c_φ = √(R₀ν) (§1) | W uncapped | yes (this is the uncapped formula) |
| Round-8a data weight e = 1/min(W⁴, Ŵ⁵V²), M0′ 0.79997, M1′ 0.66900 (198 §1) | W⁴ uncapped branch | yes |
| Γ, Γ_g, Γ₁, C_T̃ 2.6629, C_L̃ 1.4202 | energy weight w (not an X weight) | independent of W (referee 17) |
| Z2_par (§1), Lemma T | uncapped a(η) / physical barrier | yes |
| products P1 (Ŵ/W ≤ 1), P2 (Lamb form, 1/W ≤ 1), P3 (8a), P5 | mixed | yes (referees 18/19) |
So the chain's numbers **stand** with uncapped W. With capped Ŵ they do not (Z2_par ∝ 70^{(γ₂+1)/2}; referee 17b-2).
**What changes** is the interface input only. The k = 0 traces (T_W, S_f^tr, L_f^tr, the u_c term "80 T_W") must be sups in the
uncapped W. If the interior certificate delivers them in the capped Ŵ (ASM_WD3), the conversion costs
sup W/Ŵ = sup √((1+t)/(1+tanh t)):
- **on the line x = R₀, |y| ≤ R₀** (8a's trace line; t ≤ R₀(√2−1) = 82.8): **≤ 6.47**;
- on the ring r = R₀ (t ≤ 2R₀): ≤ 14.16 (at θ = π).
This multiplies only the trace part of b0 (u_c's 80 T_W), not the Γ-chain part. **Requirement (OPEN, ASM):** the k = 0 rows
sup W|u₀| and sup W|ω₀| are uncapped (a new velocity row is added), the k ≠ 0 rows stay capped, and P2 is written in Lamb form so
the capped row sup Ŵ²|∇ω₀| is dropped (referee 20 (2)). Or pay ×6.47 on the trace inputs.

## 3. (b) E_int back-reaction: sharpened. Status: **REDUCED** (the constant is computed, IND; two named first-level inputs remain)
Setting (r8b): sup_{|z|≤R₀}|u_ind| ≤ C_BS sup_τ‖φ₁‖_H, with φ = xν^{½}ω and ‖φ‖²_H = ∫|φ|²e^{η²/4}dη. The Cauchy–Schwarz slice density is
ρ_raw(x′) = (2π)^{-1} x′^{-½} (∫e^{-η²/4} d(x′,η)^{-2}dη)^{½}, where d = √(x′²+νx′η²) − R₀ is the distance to the disc (uniform in z).
**Where the mass is:** the quantiles of C_BS are at s = x′ − R₀ = 0.007 / 0.13 / 1.2 / 8.6 (25/50/75/95%). So C_BS is dominated by the
**contact point** (R₀, 0), where the exterior slice touches the disc. It is not a far-field effect, and the O(R₀^{-1/2}) or dipole
decay removes only the tail.

**Step 1: odd-class cancellation (rigorous structure).** φ₁ is odd in η, so ∫φ₁dη = 0 on every slice. Therefore
∫K(z−z′)φ dy′ = ∫[K(z−z′) − K(z−(x′,0))]φ dy′, and |ΔK| ≤ min(∫₀^{|y′|}dt/d(x′,t)², 1/d + 1/s). Taking the min of the two slice
densities gives
**C_BS^odd = 0.1750** (grid; × 0.2706/0.2691 → **0.176**). This is the far tail (s ≳ 3) killed: density ~ s^{-2} instead of s^{-1}.
The contact part is untouched.

**Step 2: φ₁(τ₀) = 0 (the contact part).** The Γ chain's L¹-in-time forcing constant (agrp_gamma_table: Γ_int = e^I/(1−ε₀T̄)) gives
‖φ₁(τ)‖ ≤ Γ_int(τ−τ₀) sup‖S‖, together with ‖φ₁(τ)‖ ≤ Γ_g sup‖S‖. So ‖φ₁(τ)‖ ≤ w(τ)·(Γ_g sup‖S‖), with w = min(1, (τ−τ₀)/τ*),
τ* = Γ_g/Γ_int and τ − τ₀ = ln(x′/R₀) ≈ s/R₀. The contact slices s ≲ 1 have w ≈ s/(R₀τ*) ≈ 1e-3. Re 65: Γ_int = 1.4330 (T̄ 1.6754)
or 1.3226 (even T₀); Γ_g = 4.0086 (195). So τ* = 2.80 (or 3.03).

| τ* | 0.5 | 1 | 2 | **2.80** | 3.03 | 5 |
|---|---|---|---|---|---|---|
| C_BS^w, without cancellation | 0.065 | 0.051 | 0.036 | 0.030 | 0.028 | 0.020 |
| **C_BS^w, odd + time weight** | 3.8e-3 | 2.1e-3 | 1.1e-3 | **7.9e-4** | 7.3e-4 | 4.4e-4 |

**New constant: C_BS^eff = 7.9e-4** (τ* = 2.80; ≤ 2.1e-3 even at τ* = 1). The loop coefficient becomes
**C_BS^eff × b0 = 7.9e-4 × 89 = 0.070·Lip_int** (was 0.2706 × 89 = 24.1). On the r8b normalisation (× n0 = 3.718) it is 2.9e-3 D
(was 0.948 D). This is a factor ≈ 340.

**Inputs that remain (named):**
- (R-a) The time-weight applies to the part of the exterior vorticity that vanishes at τ₀, i.e. k1 in its repaired variable. The
  physical trace m0 = −ε₀T̃φ0 (referee 19) does not vanish. Its back-reaction is bounded with C_BS^odd:
  ≤ 0.176 · ε₀ · ‖T̃‖ = **0.046** per unit of the free-part H-level norm of φ0. It multiplies the free-part constant (O(1–2)), not b0.
  The H-membership of T̃φ0 (φ0 has polynomial tails) must be checked.
- (R-b) The Γ_int bound is needed at the level at which C_BS is applied (the φ-level, n0). The formula exists (agrp_gamma_table
  "Gamma_int"). The identification τ* = Γ_g/Γ_int at that level is to be confirmed line by line.
- Unchanged: the ν-DtN part (a) (9.5e-3 t_wx + 2.2e-3 t_ux) and the free part in the disc (c) (9.9e-3‖g‖, still OPEN under the
  repaired data weight).
**Consequence for the architecture.** Referee 17 said the Ŷ-weighted Lip_int ~ 27 at the ring. Round 24's NO-GO estimate
(9.7 Lip·C_div, realistic ≈ 430) contained C_BS = 0.265, and rescales by 7.9e-4/0.2706 = 2.9e-3 to **≈ 1.3** (target T1 = 0.15). The
Neumann route moves from "3 orders off" to "O(1) off": still **not** feasible without interior numbers, so the DtN-coupled
certificate remains the recommendation. The same two-step bound also cuts the Biot–Savart model-error contribution to η₀ in
the DtN architecture by the same factor.

## 4. (A-iv) ε_ell as an H bound. Status: **REDUCED** (exact identity and exact constants; three source norms to name)
**Identity (sympy-verified, residual 0).** Let D := ∂_τ − (η/2)∂_η (= x∂_x at fixed y), u = x^{-½}f, S̃ := f_τ − Lf (everything that is
not L, including the ε-terms and the data), and L = ∂² + (η/2)∂ + ½. The exact-Oseen term −νu_xx adds to the f-equation
**E_ell f = (ν/x)(D−½)(D−3/2)f = (ν/x)[(D−3/2)S̃ + ∂²S̃ + ∂⁴f]**.
(It uses ∂D = (D−½)∂, hence D∂² = ∂²(D+1), and (D−½)f = ∂²f + S̃.) There is no η²-weight and no near-source singularity.
The frozen-mode issue of referee 5(a) does not arise: the identity holds for the actual non-autonomous f.
**Hermite constants (exact, closed form).** φ_n = ∂ⁿG, ‖φ_n‖²_H = 2√π n! 2^{-n}, Lφ_n = −(n/2)φ_n, so ∂^{2j} is a pure shift:
- **even class n ≥ 2** (k: flux-free, λ ≥ 1): c₂ = ‖∂²L^{-1}‖ = √12/2 = **1.7321**; c₄ = ‖∂⁴L^{-2}‖ = √360/4 = **4.7434** (attained at n = 2);
- n ≥ 1 (for reference): c₂ = √6 = 2.4495; c₄ = √120 = 10.954.
(Referee 5(c)'s "c ~ 1–2" is confirmed for c₂. For η²: ‖η²L^{-1}‖ → 16 asymptotically, but it is not needed.)
**Bound.** With L²f = f_ττ − S̃_τ − LS̃ and (η/2)∂ = L − ∂² − ½, in window norms:
‖E_ell f‖ ≤ (ν/R₀)[(1+c₄)‖S̃_τ‖ + (1+2c₂+c₄)‖LS̃‖ + 2‖S̃‖ + c₄‖f_ττ‖]
= **1.538e-4 · [5.743‖S̃_τ‖ + 9.207‖LS̃‖ + 2‖S̃‖ + 4.743 m3]**.
The m3 term (m3 = 34.39 D, 198 §3; window ‖φ_ττ‖-level) gives **0.0251 D**. With S̃ = data + ε(τ)(T̃-terms), the indicative size of
the S̃-terms is ≈ 1.5e-4·(5.7(D_τ + ε₀T̄m3) + 9.2(‖LS‖ + ε₀C_L̃ m2)) ≈ 0.01–0.02 D, so the total is **≈ 0.04 D** (indicative).
**What remains:** (i) name the rows ‖LS_data‖ and ‖L T̃ f_τ‖, and use window (not sup) norms consistently, since m3 is window-L²
(referee 5(a)); (ii) the interface term ν‖∂_x f(τ₀)‖ (the trace, referee 5(f)); (iii) uniqueness via exterior Oseen well-posedness
(5(e)); (iv) the pressure's far-field part is routed to the Oseen side (5, not an H defect). None of these is a new estimate type.

## 5. (A-v) Exact-Oseen ∂₁Φ slice lemma (near / intermediate / far). Status: **CLOSED (IND)** for the lemma; C_τ **REDUCED**
Φ = (a/π)e^{az₁}K₀(a|z|), a = 1/(2ν) = 16.25; ∂₁Φ = (a²/π)e^{az₁}[K₀(ar) − (z₁/r)K₁(ar)]. N₁(t) := ∫|∂₁Φ(t,y)|dy (scipy quad).

| t | 1e-3 | 0.01 | 0.1 | 1 | 10 | 100 | 1e4 | heat value |
|---|---|---|---|---|---|---|---|---|
| t·N₁(t) | 0.023 | 0.129 | 0.348 | 0.463 | 0.4817 | 0.4837 | 0.48394 | E\|X²−1\|/2 = 0.48394 |
- **Far and intermediate, a single bound: t·N₁(t) ≤ 0.4840 for all t > 0**, increasing to the heat value (grid 1 → 1e5, sup 0.48394).
  The K5-type factor (1 + 1/(at)) that referee 13 required is **not needed**: exact Oseen lies *below* the heat value. The near /
  intermediate / far split collapses.
- **Near:** ∫_{0}^{1}N₁ = 1.684; upstream ∫_{-∞}^{0}N₁ = 1.0000 (N₁(−1) = 2.5e-13); ∫∫_{|z|<1}|∂₁Φ| = 2.651.
  With the prefactor ν: **ν·∫_{-1}^{1}N₁ = 0.0826** (the old bound was "2a·ν = 1").
- **Use in D_p u = O*((D_p+1)g) − (∂₁O)*(νu_x).** Slice-sup data (1+s)^{-2} gives sup|∂_x u₀(x,·)| ≤ 0.968/x + O(ln x/x²). One more pass
  gives the elliptic source's contribution to sup x^{½}|D_p u₀| ≤ 0.968ν ln x/x^{½} + 0.0826·O(x^{-1}) ≈ **0.011‖g‖** at R₀ = 200
  (≤ 0.02 with the ln-terms). Hence **C_τ ≤ M0′(‖(D_p+1)g‖) + trace terms + 0.02‖g‖**. This replaces 198's heuristic
  "sup f0·(1+O(R₀^{-1})) + 0.1".
**What remains:** the D_p g data row (‖D_p g‖, i.e. the D_τ row) as an interior certificate output, and the trace part (u_c with
D_p on the trace). The lemma values are float quadrature (IND). For arb: t·N₁ is monotone, and the asymptotic series
0.48394(1 − O(1/(at))) gives the tail.

## Summary
| item | status | key numbers |
|---|---|---|
| (A-ii) Z2_par | OPEN (residual) | Z2_par = 2.69e3 (gap 0.1, η ≤ 57); Y ≤ 1.34e-6 (b0 69) / 3.55e-7(1−η) (DtN, b 260) at Z1 = 0 |
| (a) uncapped W | CLOSED (constants) / OPEN (ASM rows) | all chain constants already uncapped; capped traces cost ≤ 6.47 (line) / 14.16 (ring) |
| (b) E_int BS | REDUCED | C_BS 0.2706 → 0.176 (odd) → **7.9e-4** (+ φ₁(τ₀) = 0, τ* 2.80); loop 24.1 → **0.070·Lip_int**; residual term 0.046 (free part) |
| (A-iv) ε_ell | REDUCED | E_ell = (ν/x)[(D−3/2)S̃ + ∂²S̃ + ∂⁴f]; c₂ 1.732, c₄ 4.743; m3 term 0.025 D, total ≈ 0.04 D (indicative) |
| (A-v) ∂₁Φ slice | CLOSED (IND) | t·N₁ ≤ 0.4840 for all t > 0; near ν∫N₁ = 0.083; C_τ ≤ M0′‖(D_p+1)g‖ + trace + 0.02 |

## Referee 200 (hostile; reruns 2026-09-30)
Reran `cbs2.py`, `slice.py`, `z2.py`, `gg.py` and `gi.py`; all tables reproduce. Specific values: C_raw 0.26914, C_odd 0.17496, C_w (τ* 2.797) 7.87e-4, quantiles s = 0.0072 / 0.132 / 1.19 / 8.56, Γ_int 1.43302 / 1.32263, and Z2_par (0.1, 57) 2689. For t·N₁ I get 0.3484, 0.4631, 0.4817, 0.48372, 0.48392 and 0.483941 at t = 0.1 … 1e4. At t = 1e5 the value is 0.483937: quadrature noise, still ≤ 0.48394.
| item | verdict | notes |
|---|---|---|
| 1 (A-ii) Z2_par | **ACCEPTED** | Z2_par 2.69e3. The Y thresholds are 1.34e-6 and 3.55e-7(1−η). Status stays OPEN (Y is an orbit output). |
| 2 uncapped W | **ACCEPTED** | sup √((1+t)/(1+tanh t)) is √(83.8/2) = 6.47 on the line and √(401/2) = 14.16 on the ring. The ASM rows are still OPEN. |
| 3 (b) Step 1, odd cancellation | **ACCEPTED_WITH_NOTES** | The step needs ∫φ₁dη = 0 **on each slice for every element of the Newton ball**. That holds only if the k = 0 exterior class is restricted to Fix(S) (ω odd in y), so state the restriction. The ΔK bound (min of the segment-gradient bound and 1/d + 1/s) is correct: every point on the segment is at distance ≥ d(x′,t) from the disc. Result: 0.176. |
| 3 (b) Step 2, time weight → 7.9e-4 | **ACCEPTED_WITH_NOTES (structure); REJECTED as applied to b0** | The bound ‖φ(τ)‖ ≤ Γ_int(τ−τ₀)sup‖S‖ is legitimate **only for the zero-initial-data part** (k₁ with its repair εT₀k₁). Both w and τ* = Γ_g/Γ_int presuppose that the loop input is Γ_g·sup‖S‖. b0 = 89 (and n0) includes trace and free contributions (u_c's 80 T_W, the f_wp/f_c data), and at the contact point those equal the trace, which does **not** vanish at τ₀. The contact region carries about 50% of C_BS at s < 0.13. There the physical vorticity *is* the trace, so the time weight has nothing to act on. Correct statement: loop = 7.9e-4·(Γ_g sup‖S‖ part) + 0.176·(everything non-vanishing at τ₀). The "0.070·Lip_int", the "factor ≈ 340" and the round-24 rescale "430 → 1.3" hold **only if** the non-vanishing part is split off, and that split has not been computed. Until it is, the honest round-24 rescale uses C_odd: 430·0.176/0.265 ≈ **2.9e2**, not 1.3. The argument does not assume its conclusion. It does rest on (R-a) and (R-b), and (R-a) is the dominant term, not a side residual. |
| 4 (A-iv) ε_ell | **ACCEPTED_WITH_NOTES** | I checked c₂ = √((n+1)(n+2))/n at n = 2, which gives 1.7321, and c₄ = 4.7434. Both are maxima over n ≥ 2 because the ratio decreases to 1. The ≈0.04 D total is indicative only. REDUCED. |
| 5 (A-v) slice lemma | **ACCEPTED (IND)** | t·N₁ ≤ 0.4840 (the heat value is 4φ(1)/2 = 0.48394). Upstream ∫ is 1.0000 and ∫₀¹ is 1.6844. For arb, monotonicity needs a proof, not a grid. C_τ is REDUCED. |
Final: A-ii OPEN. (a) CLOSED (constants) / OPEN (ASM). (b) **REDUCED, with the effective constant 0.176 (odd) until the trace/free part of the loop input is separated.** 7.9e-4 applies to the k₁ part only. A-iv REDUCED. A-v CLOSED (IND).
