# 206. arb certificates: (1) the r8b Biot–Savart loop, (2) the (A-v) ∂₁Φ slice lemma

Parameters: ν = 2/65, D = 1.3635, R₀ = 200, A = D/√(4πν), ε₀ = A R₀^{-½} = 0.155052.
Scripts in `scripts/`:
- `arb206_loop.py` (python-flint arb plus exact sympy; ~1 s).
  Run: `PPL_NU=0.03076923076923077 PPL_D=1.3635 R8_G=0.93065 R8_A=0.56994 R8_C="3.718 5.855 4.669 12.442" python3 arb206_loop.py`
- `arb206_slice.py` (arb bound, mpmath/scipy IND checks; ~20 s). Run: `python3 arb206_slice.py`

## 1. Biot–Savart loop in arb. Status: **CLOSED (arb), conditional on the upstream inputs listed below**

### 1a. Kernel constants: every one is exact
- Each r8b kernel κ(η,s) is a polynomial on 0 ≤ η ≤ s. So ∫₀ˢκ² and ∫₀ˢ|κ| are exact monomials c·sⁿ.
  - The sign splits are |s−2e| at s/2 and (s²−3e²)/8 at s/√3.
  - Every other kernel is ≥ 0 on (0,s). The only sign change is at the endpoint e = s.
- The constants are then Gaussian moments, ∫₀^∞ sⁿe^{-s²/4}ds = 2ⁿΓ((n+1)/2).
  - C2 = (∫₀^∞ e^{-s²/4}∫₀ˢκ²)^{½}.
  - C1 = √2 (∫₀^∞ e^{-s²/4}(∫₀ˢ|κ|)²)^{½}.

| κ | ∫κ² | C2 | ∫\|κ\| | C1 |
|---|---|---|---|---|
| 1 | s | √2 = 1.4142136 | s | 2.6626707 |
| s−e, \|s−2e\| | s³/3 | √(8/3) = 1.6329932 | s²/2 | 3.2610923 |
| e/2 | s³/12 | 0.81649658 | s²/4 | 1.6305462 |
| (s−e)²/2 | s⁵/20 | 1.7888544 | s³/6 | 3.4374931 |
| e(s−e) | s⁵/30 | 1.4605935 | s³/6 | 3.4374931 |
| (s²−3e²)/8 | s⁵/80 | 0.89442719 | √3 s³/18 | 1.9846376 |
| 3e/4 | 3s³/16 | 1.2247449 | 3s²/8 | 2.4458192 |
| 1/2 | s/4 | 0.70710678 | s/2 | 1.3313354 |

All values agree with r8b's mpmath values to the printed digits.

### 1b. Local sups, pairing sups and Schur constants

| constant | closed form | value |
|---|---|---|
| sup (η/2)e^{-η²/8} | e^{-½} (η = 2) | 0.60653066 |
| sup (η²/4)e^{-η²/8} | 2e^{-1} (η² = 8) | 0.73575888 |
| mu_v = sup\|G″\|e^{η²/8} | 2e^{-5/4} (η² = 10) | 0.57300959 |
| mu_u = sup\|(ηG)″/2\|e^{η²/8} | m = (η³/8 − 3η/4)e^{-η²/8}; m′ = 0 ⇔ η⁴ − 18η² + 24 = 0; max at η² = 9 + √57 | 0.67782060 |
| ‖(ηG)″/2‖_H, ‖ηG″‖_H | Gaussian moments | 1.6305462, 4.2100521 |
| √π‖G erf(η/2)‖_H | √π·(2√π/3)^{½}, from ∫e^{-x²}erf²x = √π/3 | 1.9267119 |
| r = (1−a)g, β = ¼ + r/2 | — | 0.40023534, 0.45011767 |
| c_S = Γ(1+β)(ν/R₀)^{β/2}; c_split = (π(1−2β))^{-½} | arb Γ | 0.12278273; 1.7862272 |
| ρ_q | closed form | 2.6990989 |
| m3 (D_τ = D) | r8b formula | 32.019628 |
| ‖Du‖, ‖Dv‖ | — | 1.2202515, 4.1374755 |
| F = (1−e^{-1})^{-½} | — | 1.257766555 |

- r8b took its local sups by grid max. Here they are the exact analytic maxima; the grid happened to hit the attaining points.
- **Finding: the entrainment coefficients in r8b are hard-coded Re = 50 values.** They are 1.0e-3 and 2.6e-3, from A_ROUND4 §3.4. The formula is ε₀²√(ν/R₀)·‖·‖_H·1.9267. At Re = 65 it gives **9.368e-4 and 2.4188e-3**. The hard-coded values are therefore conservative, by 7%.

### 1c. Loop, with F applied to both ent u and ent v (referee 199)

| run | inner u | inner v | ent u | ent v | raw | **loop** |
|---|---|---|---|---|---|---|
| g 0.93065 (r8c set), ent recomputed | 0.128245 | 0.367599 | 0.013397 | 0.144384 | 0.653625 | **0.694296** |
| g 0.93065, ent hard-coded (r8b) | 0.128245 | 0.367599 | 0.014301 | 0.155200 | 0.665345 | **0.709036** |
| g 0.9078 conservative, ent recomputed | 0.130009 | 0.373140 | 0.013544 | 0.146088 | 0.662780 | 0.703928 |
| g 0.9078 conservative, ent hard-coded | 0.130009 | 0.373140 | 0.014458 | 0.157031 | 0.674637 | 0.718842 |

All arb radii are ≤ 5e-7.

**Certified loop ≤ 0.6943 at the r8c set (≤ 0.7040 at conservative g), with the entrainment recomputed at Re = 65.**
If the r8b hard-coded entrainment is kept, the loop is ≤ 0.7091 (0.7189). This reproduces referee 199's 0.709.

Inputs taken as given, not re-certified here:
- T̄ = 1.675108, C_L̃ = 1.42005, Z_n = 0.99998;
- g, a_g + d₂ = 0.56994, and (n0, n1, LkJ, m2), all from r8c/199 (arb, rounded up);
- the r8b structure itself: the Schur bound, the Hilbert-transform entrainment bound, and m3 at D_τ = D.

The loop is monotone increasing in each of these inputs.
What changed from 199: the step is no longer "mpmath quadrature (IND)". Every constant is now exact or in arb.

## 2. (A-v) slice lemma. Status: **CLOSED (analytic proof; arb evaluation of the bound)**. Constant corrected: 0.48394 → **2φ(1) = 0.4839414491**

**Theorem.** For all t > 0,
  **t·N₁(t) ≤ 2φ(1)·x eˣE₁(x) < 2φ(1) = E|X²−1|/2 = 0.48394145, with x = t/ν.**
The sup equals 2φ(1), it is not attained, and it is approached as t → ∞ (the heat limit).
- **Correction:** the claim "≤ 0.48394" in docs 200 and referee 200 is false by 1.4e-6. The sup is 0.4839414 > 0.48394.
  Use **0.4839415**. The 0.4840 of 200 §5 stands.

**Proof.**
1. **Subordination.** Φ = (1/(2πν))e^{x/(2ν)}K₀(r/(2ν)) is the fundamental solution of −νΔ + ∂ₓ. It can be written as
   Φ(t,y) = ∫₀^∞ w_t(s) h_s(y) ds, where
   - w_t(s) = (4πνs)^{-½} e^{-(t−s)²/(4νs)}, and
   - h_s is the centred Gaussian with variance 2νs.

   The identity follows from K₀(√(p²+q²)) = ½∫₀^∞ e^{-v−(p²+q²)/(4v)} dv/v.
   - w_t is a GIG(p = ½, a = 1/(2ν), b = t²/(2ν)) density, and ∫w_t = 1.
   - w_t has a monotone likelihood ratio in t: w_{t₂}/w_{t₁} = exp((t₂−t₁) − (t₂²−t₁²)/(4νs)), which is increasing in s for t₂ > t₁.
2. **Integration by parts.** Let C(s) := ∂_t∫₀ˢw_t = ∂_t P_t(S ≤ s). By step 1, C ≤ 0, and C(0) = C(∞) = 0.
   - ∂_s h_s = ν∂_y²h_s. Hence ∂₁Φ = ∫∂_t w_t h_s ds = −ν∫C(s)∂_y²h_s ds. The boundary terms vanish because C is exponentially small at s → 0 and w decays as s → ∞.
   - ‖∂_y²h_s‖_{L¹} = E|X²−1|/(2νs) = 4φ(1)/(2νs).
   - Therefore N₁(t) ≤ 2φ(1)∫₀^∞|C(s)|ds/s = −2φ(1)∫C/s = 2φ(1)·(d/dt)E_{w_t}[log S].
3. **Closed form.** For the GIG density, E log S = log√(b/a) + ∂_pK_p(√(ab))/K_p(√(ab)) at p = ½.
   - DLMF 10.38.7 gives ∂_pK_p(z)|_{p=½} = √(π/2z) E₁(2z)e^{z}.
   - With z = t/(2ν), this gives E log S = log t + e^{2z}E₁(2z).
   - Then t·(d/dt)E log S = x eˣE₁(x), with x = t/ν. (The dz-derivative terms ±1/z cancel.)
4. **Final inequality.** From E₁(x) = ∫ₓ^∞e^{-u}du/u < e^{-x}/x, we get x eˣE₁(x) < 1. The limit t → ∞ is the heat slice value 2φ(1), so this sup is sharp. ∎

**Checks** (`arb206_slice.py`):
- 2φ(1) = 0.483941449038 (arb). The bound is evaluated in arb. It is 0.28860 at x = 1, 0.47920 at x = 100, and 0.48389 at x = 1e4.
- mpmath checks at t = 0.05, 1, 20:
  - ∫w = 1;
  - E log S matches the closed form to 12 digits;
  - t·dE/dt equals x eˣE₁(x) to 10 digits;
  - C ≤ 0 on the grid, up to noise of 1e-37.
- High-precision t·N₁ uses the zero-mass form: ∫∂₁Φ dy = 0 for t > 0, and there is a single sign change y* ≈ √(t/a).
  So N₁ = 4∫₀^{y*}(−∂₁Φ). At dps 40 it gives, against the bound:

| t | 1 | 10 | 100 | 1e3 | 1e4 |
|---|---|---|---|---|---|
| t·N₁ | 0.4631182 | 0.4817243 | 0.4837183 | 0.4839191 | 0.4839392 |
| bound | 0.4698917 | 0.4824615 | 0.4837926 | 0.4839266 | 0.4839400 |

- The scipy grid (a200-style) exceeds the bound by 7e-7 at t = 1e4. That is quadrature noise: the dps-40 value there is 0.4839392.
- The proof does not use any of these numbers. They are consistency checks (IND).

**Consequences for 200 §5.**
- The "near / intermediate / far" slice lemma is now proved uniformly on t > 0, with no grid.
- A sharper, t-dependent form is also available: t·N₁ ≤ 2φ(1)·x eˣE₁(x), where x = t/ν.
- Not treated here: the near-field numbers of 200 §5 (∫₀¹N₁ = 1.684, upstream 1.000, ν∫₋₁¹N₁ = 0.0826) remain IND quadrature.
  - The upstream mass can be obtained the same way: for t < 0, ∫Φ(t,·)dy = e^{t/ν}.
  - Also not treated: the C_τ rows, which stay REDUCED.

## Summary

| item | result | status |
|---|---|---|
| 1 BS loop | exact kernel constants (monomials × Gaussian moments), exact sups, arb Schur/ρ_q; F = 1.25777 on both ent terms; loop **0.6943** (recomputed ent) / **0.7091** (r8b hard-coded Re-50 ent); conservative g: 0.7040 / 0.7189 | CLOSED (arb), given the r8c/upstream inputs |
| 2 slice lemma | t·N₁ ≤ 2φ(1)·x eˣE₁(x) < 2φ(1) = 0.4839414 (sharp); 0.48394 corrected to 0.4839415 | CLOSED (analytic proof) |

## Referee 205/206/207 — doc 206
Reran `arb206_loop.py` with the stated env: loop 0.69429570 ± 6e-10 (recomputed ent), 0.70903619 (hard-coded) — reproduces. Checked ent by hand: ε₀²√(ν/R₀) = 2.982e-4; ×1.9267×1.6305 = 9.368e-4, ×1.9267×4.2101 = 2.4188e-3 ✓.

| item | verdict | notes |
|---|---|---|
| 1a/1b kernel constants, exact sups | ACCEPTED | monomial × Gaussian-moment reduction correct; mu_u quartic root check fine. |
| 1b ent coefficients 9.368e-4 / 2.4188e-3 | ACCEPTED_WITH_NOTES | Formula structure (A_ROUND4 §3.4) is taken as given, not re-derived; the recomputation only substitutes Re-65 ε₀, ν. |
| 1c loop 0.6943 | ACCEPTED_WITH_NOTES | CLOSED (arb) only relative to the listed inputs (T̄, C_L̃, Z_n, g, a, n0/n1/LkJ/m2, r8b Schur/Hilbert structure, m3 at D_τ = D). Use 0.7040 unless g = 0.93065 is itself arb-closed at Re 65. |
| 2 slice lemma t·N₁ ≤ 2φ(1)·x eˣE₁(x) | **ACCEPTED** | Each step checked: (1) w_t is GIG(½, 1/(2ν), t²/(2ν)) and Φ = ∫w_t h_s ds from the K₀ integral ✓; MLR ratio increasing in s ⇒ S stochastically increasing in t ⇒ C(s) = ∂_tP_t(S≤s) ≤ 0 ✓. (2) ∂_s h_s = ν∂_y²h_s (variance 2νs) ✓; IBP boundary terms vanish ✓; ‖∂_y²h_s‖₁ = E\|X²−1\|/(2νs) with E\|X²−1\| = 4φ(1) (since E(X²−1)=0 and E(X²−1)⁺ = 2φ(1)) ✓; ∫(−C)/s = d/dt E log S by IBP in s ✓. (3) √(ab) = t/(2ν) = z, K_{½}(z) = √(π/2z)e^{-z}, DLMF 10.38.7 ∂_pK_p\|_{p=½} = √(π/2z)E₁(2z)eᶻ ⇒ E log S = log t + e^{2z}E₁(2z) ✓; x d/dx(eˣE₁) = xeˣE₁ − 1 cancels the +1 from log t ✓. (4) xeˣE₁(x) < 1 ✓. Correction 0.48394 → 0.4839415 correct. Scope: t > 0 only; near-field numbers of 200 §5 remain IND. |

**Final statuses:** 1 CLOSED (arb) conditional on upstream inputs, loop ≤ 0.6943 (0.7040 conservative g). 2 CLOSED (analytic), constant 2φ(1) = 0.4839415.
