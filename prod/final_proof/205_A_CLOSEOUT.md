# 205. Theorem A closeout: (A-ii) Y_A and Z2_par levers; (A-iv) ε_ell source rows; C_τ via the (A-v) slice route; uncapped-W k = 0 rows in the assembly

Parameters: Re = 65 (diameter), ν = 2/65, D = 1.3635, R₀ = 200, A = 2.19276, ε₀ = 0.155052, R₀^{-1/2} = 0.0707107, T̄ = 1.6754, C̄ = 2.6629 (w-values, as in 200).
Scripts (scratchpad `a205/`, all < 10 s): `z2arb.py` (arb, exact-Grönwall Γ and Z2_par; env R0), `z2dec.py` (mpmath cross-check), `etab.py` (arb, c(C_τ) and η_b/b0 minimisation),
`eell.py` (arb, ε_ell total and window-forcing Γ_win), `herm2.py` (sympy), `y_A_pod.py` and `dp_ratio.py` (float, orbit-dump rows; **POD** for R = 200).
Run: `cd a205; python3 z2arb.py; python3 etab.py; python3 eell.py; python3 herm2.py` (no env needed; ν and D are hard-coded to 2/65 and 1.3635).

## 1. (A-ii) Y_A and Z2_par. Status: **REDUCED** (Z2_par lowered by an arb-closed sharpening; Y_A reduced to orbit rows; the Y check is POD)

### 1.1 What Y_A can and cannot contain
Write the group-A unknown on H₊ = {x > R₀} as f = f₀[τ] + f₂ + k₁ (A_ROUND4 l.1652). Candidate pieces of the residual F(x̄)|_{H₊} in group A's data rows (Y0, Y1, D1, D_τ):

| piece | bound | size vs target 1.3e-6 | status |
|---|---|---|---|
| (a) linear ansatz defect, **closed-form similarity ansatz** f = AG: E_ell(AG) = (ν/x)A∂⁴G (200 §4 identity, S̃ = 0, f_ττ = 0) | (ν/R₀)·A·‖∂⁴G‖_H = 1.5385e-4 · 2.19276 · 2.3059 (‖φ₄‖²_H = 2√π·4!·2⁻⁴) = **7.78e-4** | **600× too large** | CLOSED (exact) |
| (a′) linear defect with f₀ = **exact Oseen** extension of the trace (200 §5 architecture) | ≡ 0 by construction | — | CLOSED |
| (b) free×free e^{-τ/2}M[f₀]f₀ | ≈ 0.0707 · O(sup f₀ · sup φ₀) = O(10⁻¹) | not a residual | must stay a *component* (f₂ is defined as its exact response) |
| (c) f₂/k₁ cross terms (εMf₂, M[f₀]k₁, …) | O(ε₀²)–O(ε₀) | not a residual | part of the exterior fixed point (Theorem A) |
| (d) trace mismatch (interior trace vs the τ used by f₀) | 0 if τ := orbit trace; else ‖Δτ‖ in the rows S_f, S_φ, L_f, T_W, L_d with coefficients 1.4142, 2, 0.3990/0.2422, 1.4417, 1.4669 (A_ROUND4 l.1062–1076) | orbit output | REDUCED |
| (e) interior continuum residual transported to H₊ | K_tr · Y_int, K_tr = norm of the interface trace map in the rows of (d) | orbit output (C3: Y_int ≈ 3.3e-7 at Nφ = 128) | OPEN (POD) |

**Conclusion (CLOSED as a structural statement).** No closed-form far-wake ansatz can be the NK centre on H₊: its O(ν/R₀) defect alone is 7.8e-4, i.e. 600× the requirement. The exterior centre must be the **exact** Oseen extension f₀[τ̄] with f₂, k₁ carried as the Theorem-A solution operator (DtN/Schur-eliminated). Then Y_A|_{H₊} ≡ 0, and **Y_A = K_tr·Y_int + (d)**: interior residual × trace-map constant, both orbit outputs.
The "O(ν/R₀)" quantity is not small enough to be *bounded*; it has to be *removed*.

**Geometry flag (new).** Group A's trace line x = R₀, |y| ≤ R₀ (8a) lies **outside** an r ≤ 200 orbit except at y = 0. Its traces are produced from the ring r = R₀ by the k = 0 exterior Oseen solve on {r > R₀, x < R₀} (A_ROUND4 l.1605), not read off the orbit. So the ring-to-line map is part of K_tr, and a capped ring row costs the **ring** factor 14.16 (§4), not the line factor 6.47.
Alternative: cut group A at x = R₀′ = R/√2 = 141.4, so the line lies inside the orbit. Then Z2_par (lever L1, gap 0.15) = **1.41e3** (arb, `R0=141.42 python3 z2arb.py`), 7% worse. All other R₀-dependent constants (Γ, the ε₀C̄ < ½ threshold: 0.491 at 141.4, marginal) would need rerunning. Not recommended.

### 1.2 Lever L1 (no new rows): exact Grönwall instead of the Γ_g formula. **CLOSED (arb)** as a constant
Γ_g = e^I/(1−ε₀T̄)·min_{ε*}[2 ln(ε₀/ε*) + 1/δ(ε*)] (agrp_gamma_table) is a loose bound for the same energy inequality y′ ≤ μ(τ)y + s(τ), with μ = εc_c(ε) − (1−k(ε))·gap and ε = ε₀e^{-(τ−τ₀)/2}.
- Solving it exactly is a comparison argument. μ is decreasing and s is non-increasing, so freezing both at left endpoints (steps of 0.02) gives an upper bound. The tail is sup y ≤ max(y(T), e^{-ρT}/|μ(T)|).
- Result: Γ(gap) → 1.351/gap, against Γ_g(0.1) = 25.72.
- **The source does not decay in τ.** e^{-τ/2}|f||φ| ≤ e^{-τ/2}·a·√(νx)a = √ν a², because the row sup W|ω| only gives |φ| ≤ √(νx)a. So ρ = 0 is the correct case, and 200's use of the τ₀ value is exact (not a loss).

| gap | Γ (exact Grönwall) | source norm (η ≤ 57) | **Z2_par** | Y_max, b 69, Z1 = 0 | Y_max, DtN b 260 |
|---|---|---|---|---|---|
| 0.05 | 27.02 | 532.7 | 2035 | 1.76e-6 | 4.67e-7(1−η) |
| 0.10 | 13.51 | 739.3 | 1412 | 2.52e-6 | 6.70e-7(1−η) |
| **0.15** | **9.006** | **1031.9** | **1314** | **2.71e-6** | **7.19e-7(1−η)** |
| 0.20 | 6.755 | 1447.9 | 1383 | 2.58e-6 | 6.84e-7(1−η) |
| 0.30 | 4.556 | 2891.2 | 1863 | 1.92e-6 | 5.10e-7(1−η) |

(Z2 = Z2_par + 23. The source norm is an upper Riemann sum on [6, 57], M = 4000. The mpmath cross-check `z2dec.py` agrees.)
**Z2_par: 2.69e3 → 1.31e3 (gap 0.15).** Under DtN, C3's 3.3e-7 now passes at Z1 = 0 iff (1−Z1)²(1−η) ≥ 0.46 (it failed before for every η).
- Caveat (unchanged since referee 16): T̄ and C̄ are the w-weight values, and f₂'s own C_T̃ in the polynomial weight η^{3+4·gap} is still not computed.
- The 0.02 steps give a rigorous upper bound. The gap grid is coarse; the optimum lies in [0.12, 0.18] and is flat.

### 1.3 Lever L2 (new row): a decaying vorticity envelope. **OPEN** (deliverability)
Add a k = 0 row sup W·x₊^{s/2}|ω₀|. Then the source decays like e^{-ρ(τ−τ₀)} with ρ = s/2, and the collision constant drops:

| ρ | best gap | Γ | Z2_par | Y_max (DtN, b 260) |
|---|---|---|---|---|
| 1/8 | 0.05 | 6.93 | 522 | 1.76e-6(1−η) |
| 1/4 | 0.02 | 5.52 | 343 | 2.63e-6(1−η) |
| 1/2 | 0.02 | 3.30 | 205 | 4.22e-6(1−η) |

- s = 1 is the W²-type row, and that is **FALSE** for the k = 0 inverse (ASM_THEOREM §9.2 heat-mass model: sup W|ω₀| already carries a log).
- For s < 1 the same model gives W x^{s/2}|ω₀| ~ x^{s/2} log x → ∞. So the row is **not deliverable from Y₀ as it stands**.
- It would need a mass-subtracted class, i.e. the flux mode bordered and ω₀ with zero slice mass (the A1 border already removes the mass direction). Unproved; recorded as the only remaining lever on Z2_par.

### 1.4 POD check (final item 1)
`python3 y_A_pod.py <db_orbit_R200_*.npz> 150` and `python3 dp_ratio.py <same> 150 200` (seconds each; they need the R = 200 dump, which is not in this container). They print:
- k = 0 sup W|u₀−e₁| and sup W|ω₀| (uncapped vs capped) and sup W/Ŵ on the rings;
- the k = 1 rows d₁, a₁, G₁ and ‖q‖_e ≤ 2d₁G₁;
- the D_p rows and δ_p (§3.1).

Then form Y_A = K_tr·Y_int with the ring-to-line trace map. The **pass criterion** is Y_A ≤ 7.19e-7(1−Z1)²(1−η) (DtN) or 2.71e-6(1−Z1)² (Neumann glue, b 69).
IND sanity run on the R = 100 dump (r ∈ [75, 100]): sup W|ω₀| = 1.14 uncapped / 0.35 capped, and sup W/Ŵ = 10.0 on those rings (≤ 14.16).

## 2. (A-iv) ε_ell: every source row in window norms. Status: **REDUCED** (one new data row D_L; constants arb)
**Corrected expansion (sympy, residual 0, `herm2.py`):** (D − 3/2)S̃ = S̃_τ − LS̃ + ∂²S̃ − S̃. Hence
  E_ell f = (ν/x)[S̃_τ − LS̃ + 2∂²S̃ − S̃ + ∂⁴f].
The coefficient of ‖S̃‖ is **1**, not 2 as in 200 (200 was conservative).
With ∂²S̃ = ∂²L⁻¹(LS̃), ∂⁴f = ∂⁴L⁻²(f_ττ − S̃_τ − LS̃), c₂ = √3 and c₄ = √360/4 (even class, n ≥ 2):
  **‖E_ell‖_J ≤ (ν/R₀)[(1+c₄)‖S̃_τ‖_J + (1+2c₂+c₄)‖LS̃‖_J + ‖S̃‖_J + c₄‖f_ττ‖_J]**, where ‖·‖_J := sup_j ‖·‖_{L²(J_j; H)} (unit windows) throughout.

| row | definition (window norm on unit windows J_j, τ ≥ τ₀) | source | value used |
|---|---|---|---|
| ‖S̃‖_J | window H-norm of the k₁ forcing (A-norm normalisation) | = D by definition | 1·D |
| ‖S̃_τ‖_J | forcing of h = k_τ: D_h = D_τ + 1.0365 D (A_ROUND4 l.944); D_τ := sup_j‖S_τ‖_{L²(J_j;H)} = x∂_x of the curl data | certificate data row D_τ; 1.0365 is the Re = 50 constant (**recheck at Re 65**) | D_τ + 1.0365 D |
| ‖LS̃‖_J | **NEW row D_L** := sup_j‖L S̃‖_{L²(J_j;H)}. Content: (i) data part: ν x²∂_y² and y∂_y of the curl data q (the D_p-row of §3 plus one more y-derivative) in H; (ii) ε-part: ‖L(εT̃k)‖ ≤ ε₀ C_L̃ ℓ₀ with C_L̃ = 1.4202 and ℓ₀ = window ‖Lk‖; (iii) e^{-τ/2}M[f₀]k₁: its L needs sup|∂_η²f₀|, sup|∂_η³f₀| (new f₀ sups, same Poisson/Oseen constants) | certificate + group A | λ·D (λ := D_L/D) |
| ‖f_ττ‖_J | m3 = window ‖φ_ττ‖ | r8c consistent set (199 §2 table), at D_τ = D | 32.02 D (200 used 34.39) |
| interface | (ν/R₀)‖R₀∂_x f(R₀,·)‖_H on the first window (referee 5(f)) | trace rows t_wx, t_ux (interior outputs) | symbolic: (ν/R₀)·T_x |
| m3 first window | ‖χφ₀′(τ₀)‖ (MR trace; A_ROUND4 l.1016 (iv)) | interior output | inside m3 |

**Total (arb, `eell.py`), per unit D, with D_τ = D:**
  ε_ell ≤ 1.5385e-4·[5.7434·2.0365 + 9.2075 λ + 1 + 4.7434·32.02] = **0.02532 + 1.416e-3·λ** (+ (ν/R₀)T_x).
Breakdown: m3 0.02337 (92%), S̃_τ 0.00180, S̃ 0.00015, LS̃ 0.00142 λ. With 200's m3 = 34.39: 0.02705.

**Pairing.** ε_ell is a window-L² bound, so it must be paired with the window-forcing constant Γ_win (sup y ≤ Σ_j ‖e^{∫μ}‖_{L²(J_j)}·‖s‖_J), not with the sup-forcing Γ_g.
- At the k₁ gap 0.9078 (exact Grönwall, integer-t grid, t ≤ 40): **Γ_win = 1.836** (the asymptotic value is Mf(0.9078)/(1−ε₀T̄)).
- **Neumann defect ε_ell·Γ_win = 0.0465 + 0.0026 λ** (< 1 with a wide margin for any λ ≤ 300).
- The grid sup over t is IND-level. The integrand is monotone, so an arb proof needs only a tail argument.

**Remaining:** the D_L row (certificate), the Re-65 value of the 1.0365 coefficient and of the m3 split (αD + βD_τ), the T_x trace row, and the class condition (c₂/c₄ are the even n ≥ 2 values; for the odd φ-class n ≥ 3 they are smaller, so this is conservative).
Uniqueness (5(e)) and pressure routing (5(iv)) are unchanged from 200.

## 3. C_τ via the (A-v) slice route; M[f₀]k₁ coefficient; η_b / b0. Status: **REDUCED** (the formula is closed; the row δ_p is a certificate output and IND data say it is O(3–30))
### 3.1 The D_p g data row, precisely
- D_p := x∂_x + y∂_y = r∂_r (radial Euler operator; it commutes with the polar frame).
- **Row:** δ_p := ‖r∂_r g‖_e/‖g‖_e and δ_p^q := ‖r∂_r q‖_{e}/‖q‖_{e}, with ‖h‖_e := sup_{r≥R₀} min(W⁴, Ŵ⁵V²)|h| (the Round-8a data weight, uncapped W⁴ branch). This is the weight in which M0′ = 0.79997 and M1′ = 0.66900 were computed.
- **How the certificate supplies it:** g = Σ_{j≠0} ω_{−j}u_j^⊥ (the k = 0 Reynolds stress of the k ≠ 0 exterior fields). It must be certified **on the product** g, not by the product rule:
  - D_p hits the phase e^{±ijΩx} of each factor, which gives O(ΩR₀) ≈ 88 per factor, and those terms cancel only in the product.
  - IND (`dp_ratio.py`, R = 100 dump): the product-rule bound / ‖g‖_e is 137–345, while the direct δ_p = 2.6 (r ∈ [20,40]), 8.9 ([40,60]), 33 ([60,80]), 19 ([80,90]).
  - The outer rings are polluted by the r = 100 boundary.
- **Flag:** on that dump ‖g‖_e itself grows with r (9.7 → 72 from r ≈ 30 to 100). The weight W⁴ outgrows the street's slow decay κ ≈ νΩ² ≈ 6e-3. So sup_{r≥R₀} in ‖g‖_e is attained far downstream, at x ~ 1/κ, and must be taken over the certificate's k ≠ 0 exterior extension, not at R₀.
- Trace rows (with real traces): S_D^tr := sup_{|y|≤R₀}√R₀|(R₀∂_x + y∂_y)u(R₀,y)| and L_D^tr := its L¹(dη). These are x∂_x and y∂_y traces (t_ux, w_y), already on the interior output list.

### 3.2 C_τ at Re = 65
- D_p f₀ = O*((D_p+1)g) − (∂₁O)*(ν u_x). With the slice lemma (200 §5; elliptic part ≤ 0.02‖g‖) and the same Poisson/half-plane constants as sup f₀:
  **C_τ ≤ M0′(1+δ_p) + max(1.4142 S_D, 0.3990 L_D) + 0.02**, with S_D ≤ (1+δ_p)M0′ + S_D^tr and L_D ≤ (1+δ_p)L_f + L_D^tr.
- Zero-trace: **C_τ = 1.931(1+δ_p) + 0.02**, i.e. 1.931 per unit of (‖g‖+‖D_p g‖), as in A_ROUND4 l.1668.
- 198's C_τ = 2.041 corresponds to δ_p = 0.046. **The IND data do not support that.**

### 3.3 M[f₀]k₁ coefficient and the η_b minimisation (arb, `etab.py`; C_mv = 8.4654; 0.001 grid)
c = 0.0707107·(1.931 + 2.007 + C_τ); m(η) = 0.04η² − 0.6 − 5.00027 η e^{−η²/4} − c; P = e^{0.2η²}Mf(m).

| δ_p | C_τ | c | η_b* | m | Mf | b0 factor e^{0.2η²}Mf·C_mv |
|---|---|---|---|---|---|---|
| 0.046 (198) | 2.039 | 0.4227 | 5.585 | 0.214 | 4.69 | 2.03e4 (reproduces 199) |
| 0.26 | 2.453 | 0.4519 | 5.640 | 0.211 | 4.76 | 2.33e4 |
| 1 | 3.882 | 0.5530 | 5.840 | 0.206 | 4.88 | 3.79e4 |
| 2.6 (IND, r 20–40) | 6.972 | 0.7714 | 6.275 | 0.202 | 4.96 | 1.11e5 |
| 5 | 11.61 | 1.099 | 6.890 | 0.200 | 5.02 | 5.65e5 |
| 8.9 (IND, r 40–60) | 19.14 | 1.632 | 7.795 | 0.199 | 5.04 | 8.08e6 |
| 31 (IND, r 90–100) | 61.81 | 4.649 | 11.67 | 0.198 | 5.05 | 2.89e13 |

**Consequences** (199 §5 and referee 17b: the b0 boundary factor B enters only the a-posteriori Gaussian row of k₁, used to kill the skew, and **not** the NK norm):
- (i) **Skew kill:** the max exponent becomes −117.9 − 16 + 2 ln B. It stays negative iff **B ≤ e^{50.9} ≈ 1.3e22**, which holds for every δ_p in the table (δ_p = 31 gives −72). So large δ_p is survivable.
- (ii) **C_mv depends on η_b once η_b > 6.** The drift sup moves with the cutoff [η_b−3, η_b] (grid): C_mv = 8.61 (η_b 6.28), 9.43 (7.80), 11.52 (11.67). This multiplies B by ≤ 1.36. It is included in the verdict of (i) but not in the table.
- (iii) Does the M[f₀]k₁ coefficient enter any NK constant other than B? 199 says no (b0 is the NK-norm constant, and C_mv enters only the boundary). **Confirm in the assembly.**
- **Status:** C_τ formula CLOSED given the slice lemma (IND). c, η_b and B are REDUCED to δ_p (a certificate row). The table covers δ_p ≤ 31.
- **Lever (OPEN):** route the tail lemma through the unrepaired physical vorticity (referee 16 reading). Its f₀ coefficient is |∇ω₀|-type and no D_p f₀ appears, which would remove C_τ from c entirely. This is to be checked line by line.

## 4. Uncapped-W k = 0 rows and a sup W|u₀| row in the assembly. Status: **specified; adoption OPEN** (deliverability needs V-a + Fix(S))
### 4.1 Rows (W² = (1+r)(1+r−x₁), **uncapped**; Ŵ² = (1+r)(1+tanh(r−x₁)))
| row | definition | domain | replaces |
|---|---|---|---|
| e (vorticity) | sup W\|ω₀\| (+ C^α_W Hölder part) | r ≥ 1 | already R1 (ASM_THEOREM §12) |
| **a₀^W (velocity, NEW)** | sup W\|∇ψ₀\| = sup W\|u₀ − e₁\| (perturbation of the uniform stream) | r ≥ 1, class Fix(S) (ω₀ odd in y) | a₀ = sup\|∇ψ₀\| (weight 1, C_u = 26.69 at R 200) is kept as a weaker companion |
| Y₀ data | inf{sup W²\|G\| : f = ∇·G} ⊕ ℝ(mass) **⊕ V-a moments**: \|∫G\| (paired with the D/mass border) and sup(1+\|y₁\|)^{3/2}\|m₂(y₁)\|, m₂ = ∫G₂(y₁,·)dy₂ | r ≥ 1 | Y₀ (R1) |
| k = 0 trace rows | T_W = sup_s W(R₀,s)\|τ_c(s)\| (line) or sup_θ W(R₀,θ)\|u₀−e₁\| (ring); S_f, S_φ, L_f, L_d unweighted/L¹ | x = R₀ line, or the r = R₀ ring | Y4₀ (in W; already R1) |
| k ≠ 0 | unchanged, R-b capped: Ŵ³V\|u_k\|, Ŵ²V\|ω_k\|, G_k = Ŵ²V\|∇ω_k\|, D_pG_k | — | — |

**Deliverability.** sup W|u₀| ≤ C·G is FALSE for plain Y₀ (ASM_N57V §2: √L failures on the wake axis, upstream and laterally).
- In Fix(S), g₂ = ω₀u₁ is odd in y, so m₂ ≡ 0 **exactly**. This kills failure (a), and the m₂ moment seminorm is then automatically 0.
- (b) and (c) are the net-flux ∫G, which the border absorbs (V-a).
- Hence a₀^W is deliverable **iff** V-a is adopted and the k = 0 exterior class is restricted to Fix(S). The same restriction is required by referee 200 (odd-class cancellation). The constant C_u^W is MISSING (to be computed from the N57V §1 kernel bound plus the moments).

### 4.2 Where the rows enter
| constant | rows used | conversion if delivered capped |
|---|---|---|
| a(η) envelope for f and φ, hence Z2_par (§1: 1.31e3) | a₀^W (f-row) and e (φ-row), both uncapped | **not convertible** (capped ⇒ Z2_par ≳ 1e4; referee 17b-2) |
| u_c: sup_{H₊}W\|u_c\| ≤ 1.4417 T_W + 1.4669 L_d (quantitative) and 80 T_W (crude) ⇒ trace part of b0 | T_W uncapped | ×6.47 (line; t ≤ 82.8) or ×14.16 (ring; t ≤ 2R₀) on T_W only |
| Round-8a data weight, M0′ 0.79997, M1′ 0.66900 | Y₀ W⁴ branch | none |
| products P1 (Ŵ/W ≤ 1), P2 (Lamb form), P3, P5 | e, a₀^W; k ≠ 0 capped | none |
| sup f₀, sup φ₀, C_τ (§3) | S_f, S_φ, L_f, S_D, L_D (weight 1) | none |
| **ASM L1 (j = 0 monomial ω₀∇^⊥ψ₀, BLOCKING)** | W²\|ω₀\|\|∇ψ₀\| ≤ e·a₀^W, **constant 1** | closes L1 if a₀^W is delivered (side benefit) |

### 4.3 Exact edits (NOT made; for the assembly owner)
| file | location | edit |
|---|---|---|
| /root/cyl/prod/ASM_THEOREM.md | §10.2-R1 l.401 (L1 "OPEN, BLOCKING") | add: "with a₀^W := sup W\|∇ψ₀\| (Fix(S), Y₀ ⊕ V-a) the j = 0 monomial is ≤ e·a₀^W; L1 closes conditional on C_u^W" |
| same | §12 l.477 | "a₀ = \|∇ψ₀\|_{C^α} with weight 1" → "a₀ (weight 1) **and** a₀^W (uncapped W, Fix(S)); Y₀ ⊕ V-a moments" |
| same | §12 l.478–479 | Lip_int: add the (e, a₀^W) pair to the distinct-monomial list |
| /root/cyl/prod/ASM_R1ADOPT.md | l.10–11 | as §12; Y5₀ stays weight 1; add the Y0 V-a moment rows |
| same | table rows Z2 (l.26), L1 (l.32), L6 (l.37) | Z2: add C_u^W (MISSING). L1: OPEN → REDUCED (e·a₀^W). L6: drop "excluding L1" once C_u^W exists |
| /root/cyl/prod/ASM_N57V.md | §4 | mark V-a ADOPTED; note m₂ ≡ 0 in Fix(S), so only \|∫G\| is a genuine new seminorm |
| /root/cyl/prod/ASM_WD3.md | l.4 (X̂: "Ŵ\|ω₀\|", "Ŵ\|∇ψ\|") | k = 0 rows → uncapped W (e, a₀^W); k ≠ 0 keep Ŵ; add the conversion lemma sup W/Ŵ ≤ 6.47 (line) / 14.16 (ring) |
| /root/cyl/prod/D3_EXTERIOR.md | l.13–15 (k = 0: "sup\|ψ\|/r + sup W\|ω\|") | add "+ sup W\|∇ψ₀\|" (velocity row) |
| /root/cyl/prod/re65/asm_nk_inputs_real.json | l.21 "X" string | "e = sup W_hat\|omega_0\| primary" → "k=0: e = sup W\|omega_0\|, a0W = sup W\|u_0-e1\| (uncapped, Fix(S)); k!=0 R-b W_hat"; add keys C_uW (null/MISSING) and ring_conv 14.16 / line_conv 6.47 |
| /root/cyl/prod/re65/asm_wd3_consts.py | l.9–10 (wake ratio t ≤ 1) | add the sups of √((1+t)/(1+tanh t)) for t ≤ R₀(√2−1) and t ≤ 2R₀ (6.47 / 14.16) |
| /root/cyl/prod/final_proof/02_LEAF_LEDGER.md | (not edited, per rules) | new leaves: C_u^W; the Y₀ V-a moment row; the Fix(S) restriction on k = 0 |

`grep -n "a₀\|Ŵ|ω₀|" ASM_THEOREM.md ASM_R1ADOPT.md ASM_WD3.md` locates every line. No asm_*.py computes a k = 0 velocity constant in W, so there is no script edit beyond the json and asm_wd3_consts.py.

## Summary
| item | status | key numbers |
|---|---|---|
| 1 (A-ii) | REDUCED; Y check **POD** | Similarity-ansatz defect 7.8e-4 (600× too big), so the exterior centre must be the exact Oseen/Theorem-A operator and Y_A = K_tr·Y_int. **Z2_par 2.69e3 → 1.31e3** (exact Grönwall, gap 0.15, arb). Y ≤ 7.19e-7(1−Z1)²(1−η) under DtN; 2.71e-6 with the Neumann glue. The decaying-row lever (Z2 → 205) is OPEN: not deliverable from Y₀. Line traces come from the ring (use 14.16) |
| 2 (A-iv) | REDUCED | ε_ell ≤ 0.02532 + 1.42e-3·(D_L/D) per D (arb). ‖S̃‖ coefficient corrected 2 → 1. Γ_win 1.836 gives Neumann defect 0.047. New row D_L |
| 3 C_τ | REDUCED | δ_p := ‖r∂_r g‖_e/‖g‖_e, certified on the product. C_τ = 1.931(1+δ_p) + 0.02. IND δ_p ≈ 3–30, so c = 0.77–4.6, η_b 6.3–11.7, B ≤ 3e13, well under the skew limit e^{50.9} |
| 4 rows | specified; OPEN | a₀^W needs Fix(S) + V-a and a missing C_u^W. It would also close ASM L1. Conversion ×6.47 / ×14.16 applies to T_W only; Z2_par is not convertible |

## Referee 205/206/207 — doc 205
Reran `z2arb.py`, `etab.py`, `eell.py`, `herm2.py` (all reproduce: Z2_par 1314 at gap 0.15; ρ-table; η_b/B table incl. 2.885e13 at δ_p 31; ε_ell 0.02532 / 0.02705; Γ_win 1.8364; sympy residuals 0). Checked A_ROUND4 l.1578–1623, 1668, 199 §5.

| item | verdict | notes |
|---|---|---|
| 1.1 structure (ansatz defect 7.78e-4 ⇒ exact Oseen centre, Y_A = K_tr·Y_int + (d)) | ACCEPTED | ring→line geometry flag correct; K_tr uncomputed (OPEN, POD). |
| 1.2 L1 exact Grönwall, Z2_par 2.69e3 → 1.31e3 | ACCEPTED_WITH_NOTES | Comparison argument valid: μ decreasing (ε ↓) and s constant (ρ = 0, correctly argued), left-endpoint freezing is an upper bound; tail max(y(T), s/\|μ(T)\|) needs μ(T) < 0, holds. Notes: gap grid 0.05 coarse (flat, harmless); T̄, C̄ still w-weight values, f₂'s C_T̃ in η^{3+4gap} weight not computed — the 1.31e3 is conditional on it. |
| 1.3 L2 decaying row | ACCEPTED (as OPEN) | non-deliverability argument (x^{s/2}log x) sound. |
| 2 ε_ell, coefficient of ‖S̃‖ 2 → 1 | ACCEPTED_WITH_NOTES | Identity verified (herm2 residual 0). Note: c₂ = ∂²L⁻¹, c₄ = ∂⁴L⁻² need S̃ (resp. f_ττ − S̃_τ − LS̃) with **no n = 1 (λ = 0) component** in the odd class, else L⁻¹ is undefined; "odd class n ≥ 3 is smaller, so conservative" silently assumes the dipole is projected out — state the projection (A1 border / flux mode). 1.0365 is still Re-50; D_L, T_x rows missing. Γ_win grid sup is IND. |
| 3.1 δ_p row definition D_p := r∂_r | **REJECTED** | A_ROUND4 round 13 (l.1578–1582, accepted l.1619–1623) fixes D_p = x∂_x + (y/2)∂_y: that is ∂_τ at fixed η and the only choice with [L_BL, D_p] = L_BL. r∂_r = x∂_x + y∂_y gives [L_BL, r∂_r] = ∂_x − 2ν∂_y² ≠ L_BL, i.e. exactly the O(1) extra source ν(∂₂₂−∂₁₁)u₀-type term round 13 eliminated; and "commutes with the polar frame" is irrelevant. The C_τ formula of §3.2 (A_ROUND4 l.1668 route) is only valid for the parabolic D_p. Hence the IND δ_p ≈ 2.6/8.9/33/19 (`dp_ratio.py`) measure the wrong row and must be recomputed with x∂_x + (y/2)∂_y (the O(ΩR₀) phase terms come from x∂_x and survive, so large values remain plausible but are unmeasured). The ‖g‖_e-growth flag (sup attained at x ~ 1/κ) stands and is serious: δ_p is not even well-defined until the k ≠ 0 exterior extension is in the certificate. |
| 3.2–3.3 C_τ = 1.931(1+δ_p)+0.02, η_b/B table | ACCEPTED_WITH_NOTES (parametric only) | Table is correct as a function of δ_p (reproduced), but the "IND" rows are keyed to the rejected r∂_r values. |
| 3 "B stays out of the NK norm" | ACCEPTED_WITH_NOTES (unverified) | Consistent with 199 §5 (C_mv only in boundary constant) but 205 (iii) itself leaves it unconfirmed; skew-kill exponent −72 at δ_p 31 includes C_mv(η_b) ≤ 11.5 correctly. Until the assembly confirms B enters no NK constant, "survivable" is conditional. |
| 4 uncapped-W rows, a₀^W | ACCEPTED (spec; adoption OPEN) | m₂ ≡ 0 in Fix(S) is correct provided the divergence potential G in the Y₀ inf is taken S-equivariant (say so). C_u^W MISSING. Edits list not applied (correct per rules). |

**Final statuses:** 1 REDUCED (Z2_par 1.31e3 CLOSED (arb) conditional on w-weight T̄/C̄; Y POD). 2 REDUCED. 3 **REDUCED, δ_p row must be redefined as ‖(x∂_x+(y/2)∂_y)g‖_e/‖g‖_e and remeasured; IND 3–30 withdrawn.** 4 specified / OPEN.
