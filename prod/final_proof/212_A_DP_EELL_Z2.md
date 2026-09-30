# 212. Group A: δ_p with the parabolic D_p; C_τ / c / η_b / b0; ε_ell with the mass projection and Re-65 c_h; C_T̃ in f₂'s polynomial weight → Z2_par, Y

Parameters as 205: Re 65, ν = 2/65, D = 1.3635, R₀ = 200, A = 2.19276, ε₀ = 0.1550518, R₀^{-1/2} = 0.0707107.
Scripts (scratchpad `a212/`): `dp_parab.py` (float, IND), `etab212.py` (arb; = a205/etab.py on the new δ_p list), `dh_arb.py` (arb), `eell212.py` (arb), `z2poly.py` (arb).
Weight constants: `re65/agrp_r8c.py <lam0> <R>` (arb, unmodified, env PPL_NU=0.03076923076923077 PPL_D=1.3635, ~3 s each).
Run: `cd a212; python3 dh_arb.py; python3 eell212.py; python3 etab212.py; python3 z2poly.py`; δ_p: `cd final_proof/scripts; [SECTOR=0.5] python3 <a212>/dp_parab.py db_orbit_R100_<grid>.npz rmin rmax`.

## 1. δ_p with D_p = x∂ₓ + (y/2)∂_y. Status: **OPEN as a number** (IND data not grid-converged beyond r ≈ 40); C_τ/c/η_b/B **REDUCED** to δ_p (arb table); "B out of the NK norm" **CONFIRMED** (with one qualification)

### 1.1 Row and implementation
- δ_p := ‖D_p g‖_e/‖g‖_e, D_p = x∂ₓ + (y/2)∂_y (A_ROUND4 round 13; ∂_τ at fixed η; [L_BL, D_p] = L_BL). ‖h‖_e = sup min(W⁴, Ŵ⁵V²)|h| (Round-8a data weight).
- g = Σ_{j=±1} ω_{−j}u_j^⊥ = 2Re(ω̄₁u₁^⊥), **Cartesian** components (D_p is not rotation-invariant, so it acts on Cartesian components; 205's polar-frame r∂_r shortcut does not transfer).
- Polar form used: D_p = (1 − ½sin²θ) r∂_r − ½ sinθ cosθ ∂_θ. Check: D_p(xy²) = 2xy² reproduced to 5.6e-4 (N384), 1.8e-3 (N192), 4.6e-3 (N96) relative (FD in ξ, spectral in θ).
- On the wake axis θ = 0 the parabolic and radial operators **coincide** (D_p = r∂_r there). So wherever the sup sits on the axis, round 13's correction does not lower δ_p.

### 1.2 IND data (three R = 100 grids)
All sectors (sup over θ):

| r-band | N96 (h .0598) | N192 (h .0299) | N384 (h .01495) | r∂_r (N384, Cartesian) | argmax (N384) |
|---|---|---|---|---|---|
| [10,20] | 9.23 | 1.92 | 2.44 | 2.44 | axis |
| [20,40] | 7.04 | 1.78 | 2.51 | 2.65 | axis |
| [40,60] | 18.3 | 3.82 | 10.3 | 14.7 | axis |
| [60,80] | 13.6 | 16.5 | 20.7 | 41.3 | θ = π/2 (lateral) |
| [80,90] | 12.4 | 10.8 | 14.0 | 28.3 | lateral |
| [90,100] | 22.1 | 11.8 | 25.7 | 46.0 | lateral |

Wake sector |θ| ≤ 0.5: [20,40] 1.70 / 1.78 / 2.51; [40,60] 4.88 / 2.49 / 10.3; [60,80] 8.90 / 8.97 / 12.9; [80,95] 58.2 / 22.4 / 25.2.

Reading (honest):
- **Not grid-converged** outside r ≲ 40, and not even monotone in h. The cause: on the axis |g| ≈ 1e-3 is a 10–15% remainder of |ω₁||u₁| ≈ 7e-3, because ω₁ and u₁^⊥ are nearly in phase quadrature. The dumps share ω₁ at the matching radii, but u₁ = ∇^⊥ψ₁ from FD in ξ differs by ≈ 8% between grids. So D_p g (∝ r·d(phase)/dr × |ω₁||u₁|) is dominated by the velocity-reconstruction error.
- Lateral argmaxes (θ ≈ π/2, 3π/2) sit where the weight min(W⁴, Ŵ⁵V²) ≈ 5.7(1+r)³ multiplies a field near noise level. They are **not** credible δ_p values.
- The parabolic D_p lowers the off-axis numbers by about 2× against r∂_r (e.g. 20.7 vs 41.3). On the axis it changes nothing.
- **Best IND estimate: δ_p ≈ 1.8–2.5 on r ≤ 40** (sup on the axis). For r ∈ [40,100], 2.5–26: unmeasured, not bounded. 205's "3–30" is withdrawn as referee 205 required; the replacement is only a converged value on r ≤ 40.
- 205's flag stands: ‖g‖_e grows with r (6.4 → 77 from r = 15 to 100). The sup over r ≥ R₀ is attained downstream, so δ_p is defined only once the k ≠ 0 exterior extension is in the certificate.

### 1.3 What the R = 200 orbit must redo (**POD**)
- δ_p must be computed from the **solver's spectral velocity** (u₁ from the Chebyshev/Fourier ψ₁, not ξ-FD of a dump), on ≥ 2 resolutions, with a convergence column.
- Command, per grid:
  `for b in "150 200" "100 150" "40 100"; do python3 dp_parab.py db_orbit_R200_<grid>.npz $b; SECTOR=0.5 python3 dp_parab.py db_orbit_R200_<grid>.npz $b; done`
  (seconds each). If the dump stores velocity, replace `ur, ut` in l.17 by the stored fields.
- Pass condition for the constants below: δ_p (converged, sector sup, r ∈ [R₀/2, R₀]) plus the far extension (x ~ 1/κ) ≤ the δ_p used.

### 1.4 C_τ, c, η_b, B (arb, `etab212.py`; C_τ = 1.931(1+δ_p) + 0.02, zero trace; c = 0.0707107(1.931 + 2.007 + C_τ); 0.005 grid on η_b ∈ [4, 16])

| δ_p | C_τ | c | η_b* | m | Mf | e^{0.2η²}Mf | B = ×C_mv(8.465) | ln B |
|---|---|---|---|---|---|---|---|---|
| 1.78 (N192, r ≤ 40) | 5.388 | 0.6595 | 6.055 | 0.2039 | 4.913 | 7.51e3 | 6.36e4 | 11.1 |
| **2.51 (N384, r ≤ 40)** | **6.798** | **0.7591** | **6.250** | 0.2016 | 4.969 | 1.23e4 | **1.04e5** | 11.6 |
| 3.82 | 9.327 | 0.9380 | 6.595 | 0.2011 | 4.980 | 2.99e4 | 2.53e5 | 12.4 |
| 10.3 | 21.84 | 1.823 | 8.095 | 0.1984 | 5.050 | 2.48e6 | 2.10e7 | 16.9 |
| 25.7 (N384, r ≤ 100) | 51.58 | 3.926 | 10.87 | 0.2007 | 4.990 | 9.14e10 | 7.74e11 | 27.4 |
| 33.4 | 66.45 | 4.977 | 12.02 | 0.1975 | 5.072 | 1.75e13 | 1.49e14 | 32.6 |
| 64.1 (N96 outlier) | 125.7 | 9.169 | 15.79 | 0.1979 | 5.062 | 2.22e22 | 1.88e23 | 53.6 |

- C_mv(η_b) grows once η_b > 6 (205 (ii): 8.61 at 6.28, 11.52 at 11.67). This multiplies B by ≤ 1.4 for δ_p ≤ 33; ln B shifts by ≤ 0.35.
- **Skew kill.** 205's criterion is ln B ≤ 50.9. It holds for every δ_p ≤ 33.4, but fails for the N96 outlier (53.6).
  - Recomputed from 199 §5: the max exponent is −117.9 (it includes log M² = 16). Replacing M² by B² gives −133.9 + 2 ln B, plus ≤ 10 for the φ′ cell barrier (A_ROUND4 l.2202). This is < 0 iff **ln B < 61.9**. So the outlier also passes; 205's 50.9 was more conservative than needed.
  - The kill is **not** the binding constraint on δ_p. The binding one is ε_ell (§2.3).

### 1.5 Where B enters the assembly (verification of 205 (iii) / referee note)
- **NK norm: B is not in it.** A_ROUND4 R17b-1 (l.2045–2046) rejects the Gaussian row in X₀, since it would make b0 ≈ 1e4·89. The row is kept as an a-posteriori property of k₁ (Lemma T, l.2101; l.2198). The NK inputs json (`re65/asm_nk_inputs_real.json`: residual_F, A_norm, Lip_DF, Z0, …) and every ASM_*.md contain no η_b, e^{0.2η²}, C_mv or B entry (grep). Group A enters them only through b0_A_eff (in A_norm) and Z2 (in Lip_DF).
- **NK constants: B does enter, but only additively and negligibly.** Lemma T's bound |φ| ≤ B·(…)e^{−0.2η²} is used for the skew term of the second-level energy in the Round-7 weight. That term feeds Γ₁ = 2.356 and the BS loop (A_ROUND4 l.1759–1760, 2137), hence b0_A_eff. Its size is ≤ poly·B²e^{−133.9+10}:
  - at δ_p = 2.51 this is e^{−101};
  - at δ_p = 33.4 it is e^{−59};
  - either way it is invisible in Γ₁ and the loop.
- The **c** coefficient itself enters only the tail-lemma margin m(η), i.e. only B. It does not enter a_g, Γ, Γ_g or Z2 (199 §5, reconfirmed).
- Status: **CONFIRMED.** Qualification: this depends on Lemma T being the only consumer of the M[f₀]k₁ margin, which is true in A_ROUND4 rounds 16–18 as written.

## 2. ε_ell. Status: **REDUCED** (constants arb; rows D_τ, D_L, T_x and the mass-projection routing are certificate/structure items)

### 2.1 The λ = 0 projection (referee 205)
- L = ∂² + (η/2)∂ + ½ on H = L²(e^{η²/4}). φ_n = ∂ⁿG and Lφ_n = −(n/2)φ_n, so the **kernel is n = 0, the Gaussian G itself**. In the φ = ∂f indexing this is φ₁ = G′, the referee's "n = 1 dipole".
- Class: k = 0 is in Fix(S) (207: ω₀ odd in y), so f (streamwise deficit) is **even** in η and only even n occur. n = 1, 3, … are absent by parity. The only mode to remove is n = 0.
- H-orthogonality: ⟨h, G⟩_H = ∫h dη. So the projection is
  **Π h := h − (∫h dη / 2√π)·G**, which is H-orthogonal: ‖Π‖_H = 1, and Π commutes with L, ∂_τ and D_p-in-τ.
- Consistency: ∫Lh dη = 0 for every admissible h (the boundary terms vanish), so Π(Lh) = Lh. ∂²L⁻¹ and ∂⁴L⁻² are therefore well defined on the inputs S̃ and f_ττ − S̃_τ − LS̃ **iff ∫S̃ dη ≡ 0 and ∫f dη ≡ 0 (flux-free)**.
- Routing:
  - k₁ satisfies k_τ − Lk = S̃, so d/dτ ∫k = ∫S̃.
  - The flux-free class for k₁ is enforced by the A1 border: the mass/flux direction G is carried by f₀ = A G[τ] (exact Oseen) together with the border unknown Q (R17 bordering note: c₀,ₓ := α Q).
  - So the (∫S̃)·G/2√π component of every k₁ forcing is **moved to the border equation for Q**, and Theorem A's k₁ equation is posed with ΠS̃.
  - Cost in ε_ell: zero, since ‖ΠS̃‖ ≤ ‖S̃‖. The moved scalar adds a row to the border block, not to ε_ell.
- **What is not yet checked:** that the border block absorbs ∫S̃ with the ε-terms included (∫ of εT̃k, M[f₀]k₁ over η). In conservative form these are ∂_η-divergences except the T̃ part, whose G-moment is ⟨T̃φ, G⟩_H. The leak constant `leakc` = 1.447 in agrp_phi/r8c is exactly this moment, so it is already carried in the r8c chain. OPEN only as a line-by-line check.
- Constants on ΠH ∩ even (n ≥ 2): **c₂ = √12/2 = 1.7321, c₄ = √360/4 = 4.7434** (attained at n = 2). These are exact operator norms, since ∂² maps φ_n ↦ φ_{n+2} with orthogonal images. They are the values 205 used, so nothing changes numerically.

### 2.2 The c_h coefficient (D_h = D_τ + c_h D) at Re 65 (`dh_arb.py`, arb, formula agrp_r8b l.46)

| input set | CL | n0 | LkJ | a | **c_h** | m3 = α D + β D_τ |
|---|---|---|---|---|---|---|
| Re 50 (ν 0.04, D 1.52) | 1.3462 | 3.502 | 4.226 | 0.533 | 1.0365 | 16.35 + 10.02 |
| Re-65 ε₀ but Re-50 CL/n0/LkJ (plain agrp_r8b with PPL env) | 1.3462 | 3.502 | 4.226 | 0.533 | 1.0712 | 16.96 + 10.10 |
| 198 inputs (LkJ 5.025, withdrawn by 199) | 1.42005 | 3.718 | 5.025 | — | 1.2991 (out_agrp_r8b_65: 1.2998) | 21.13 + 10.61 |
| **Re-65 consistent r8c set, g 0.93065 (199 §2)** | 1.42005 | 3.71793 | 4.66896 | 0.56994 | **1.23463** | **20.769 + 11.253** (= 32.022) |
| Re-65, all at g = 0.9078 (conservative) | 1.42005 | 3.8028 | 4.7048 | 0.56994 | 1.25000 | 21.105 + 11.329 |

**Answer.** 1.0712 mixes the Re-65 ε₀ with Re-50 A-norm constants, so it is wrong. 1.2991 uses 198's LkJ = 5.025, which 199 withdrew, so it is also wrong. **The correct value is c_h = 1.2346 (1.2500 conservative).** It is the same set that produced the m3 = 32.02 that 205 already used, so 205's m3 was consistent and only its 1.0365 was stale. mpmath/arb agree (agrp_r8b_re65_lkj prints 1.2346 / 1.2500).

### 2.3 ε_ell (arb, `eell212.py`)
  ε_ell ≤ (ν/R₀)[(1+c₄)(D_τ + c_h D) + (1+2c₂+c₄) D_L + D + c₄(α D + β D_τ)] (+ (ν/R₀)T_x)
  = **9.096e-3 D_τ + 1.6401e-2 D + 1.4165e-3 D_L** (consistent set); conservative: 9.151e-3 D_τ + 1.666e-2 D + 1.4165e-3 D_L.

| D_τ/D | ε_ell / D (λ = D_L/D) | Neumann defect ε_ell·Γ_win (Γ_win 1.8364, IND grid sup) |
|---|---|---|
| **1 (205 convention)** | **0.02550 + 0.00142λ** (cons. 0.02581) | **0.0468 + 0.0026λ** (cons. 0.0474) |
| 2.5 | 0.0391 + 0.00142λ | 0.072 + 0.0026λ |
| 10 | 0.1074 + … | 0.197 + … |
| 25.7 | 0.250 + … | 0.459 + … |

- 205 had 0.02532 at D_τ = D; the Re-65 c_h adds 1.8e-4.
- **Coupling to §1 (IND observation).** S_τ = ∂_τ S at fixed η is D_p applied to the curl data. So D_τ/D is the window-H analogue of δ_p, but in a different norm and not implied by it.
- The Neumann defect stays < 1 iff 9.1e-3·(D_τ/D) + 1.64e-2 + 1.42e-3λ < 0.5445, i.e. **D_τ/D < 58 − 0.156λ**.
- Status: REDUCED. The constants are arb, and c_h, the m3 split and the projection are settled. Still open:
  - the rows D_τ, D_L, T_x (certificate/POD);
  - the ∫S̃ routing check (§2.1);
  - the Γ_win grid sup (IND).

## 3. C_T̃ in f₂'s polynomial weight → Z2_par, Y. Status: **CLOSED (arb) as constants; Z2_par = 2.66e3, not 1.31e3.** Y remains **POD**

### 3.1 The weight and the constants
- agrp_r8c's weight w = e^{2m} (Gaussian core |η| ≤ R, equipotential tail) has **w ~ |η|^{4λ₀+3}**. So f₂'s weight η^{3+4·gap} is r8c's `config(λ₀ = gap, R)`.
- r8c already gives, in arb: the certified gap g (form gap minus the ν∂ₓ² commutator, so g < λ₀), ‖T̃‖_w, and C_T̃^w (DtN-extension transfer from agrp_phi's H-constants). No new code was needed, only new arguments.

| λ₀ (weight γ = 3+4λ₀) | R | g (cert.) | ‖T̃‖_w | **C_T̃^w** | ε₀C_T̃ |
|---|---|---|---|---|---|
| 0.10 | 6 | 0.0900 | 1.6759 | 5.348 | 0.829 |
| 0.15 | 6 / 6.5 / 7 / 8 | 0.140 / 0.139 / 0.136 / 0.128 | 1.6758 / 1.6753 / 1.6751 / 1.6751 | 4.648 / 4.196 / 4.104 / 4.263 | 0.72 / 0.65 / 0.64 / 0.66 |
| 0.20 | 7 | 0.1864 | 1.6751 | 3.796 | 0.589 |
| 0.30 | 7 | 0.2864 | 1.6751 | 3.406 | 0.528 |
| **0.37** | **6.8** | **0.3577** | **1.6752** | **3.216** | **0.4987** |
| 0.38 | 6.8 | 0.3677 | 1.6752 | 3.193 | 0.495 |
| 0.40 | 7 | 0.3864 | 1.6751 | 3.156 | 0.489 |
| 0.50 | 7 | 0.4864 | 1.6751 | 2.976 | 0.461 |
| (205: w-values) | — | 0.15 nominal | 1.6754 | 2.6629 | 0.413 |

- ‖T̃‖ transfers essentially losslessly (1.6751–1.6759). **C_T̃ does not.** In f₂'s own weight it is 4.1–4.6 at gap 0.15, not 2.66: the DtN transfer factor N_fac = 1 + d₁ grows as kE ∝ gap shrinks.
- **Threshold.** The energy inequality y′ ≤ μy + s with μ = εc − (1−k)g, k = εC_T̃/(1−εC_T̃), uses −(1−k)Q ≤ −(1−k)g·y. That needs k ≤ 1, i.e. **εC_T̃ ≤ ½ at τ₀**: for k > 1 the term (k−1)Q is not controlled by y. So ε₀C_T̃^w < ½, i.e. **C_T̃^w < 3.2247**, and that forces **λ₀ ≥ 0.37** (R = 6.8: 3.2161, just under).
  - The exact-Grönwall code runs for k > 1 at small λ₀ and prints Z2_par 1.42e3–1.57e3 there. **Those numbers are invalid** (listed in `z2poly.py` output only for the record).

### 3.2 Z2_par and the Y requirement (arb, `z2poly.py`; the certified g in μ, λ₀ in the weight exponent; source norm on [6, 57], M = 4000)

| λ₀ | Γ (exact Grönwall) | source norm | **Z2_par** | Y_max, Neumann b 69, Z1 = 0 | Y_max, DtN b 260 |
|---|---|---|---|---|---|
| **0.37 (R 6.8)** | **3.965** | **4737.9** | **2656** | **1.35e-6** | **3.59e-7·(1−Z1)²(1−η)** |
| 0.38 (R 6.8) | 3.874 | 5087.3 | 2787 | 1.29e-6 | 3.42e-7 |
| 0.40 (R 7) | 3.718 | 5867.6 | 3085 | 1.17e-6 | 3.09e-7 |
| 0.50 (R 7) | 3.073 | 12067 | 5244 | 6.9e-7 | 1.83e-7 |
| 205 (w-values, invalid mix) | 9.006 | 1031.9 | 1314 | 2.71e-6 | 7.19e-7 |

- **Z2_par = 2.66e3** (λ₀ = 0.37, R = 6.8, Z2 = Z2_par + 23 = 2.68e3). The 205 improvement 2.69e3 → 1.31e3 is **undone** by the weight-consistent C_T̃. The gap must now be ≥ 0.37 for the threshold, and the source norm ∝ (∫η^{3+4λ₀}…)^{½} grows by 4.6×.
- **Y bound.**
  - DtN: Y_A = K_tr·Y_int must satisfy Y ≤ 3.59e-7·(1−Z1)²(1−η).
  - C3's Y_int ≈ 3.3e-7 passes only if (1−Z1)²(1−η)/K_tr ≥ 0.92, i.e. essentially **Z1 ≈ 0, η ≈ 0, K_tr ≤ 1.09**. This is **marginal to failing** as things stand.
  - Neumann glue (b 69): Y ≤ 1.35e-6(1−Z1)², which is more room (factor 4). But 207 found E_int still binding on the Neumann routes.
- **Levers (OPEN, none executed):**
  - (i) a separate short-time estimate on [τ₀, τ₀ + 2 ln(2ε₀C_T̃)] so that small λ₀ (C_T̃ 4.1, gap 0.14) becomes admissible. That would give back roughly 1.4e3.
  - (ii) a sharper C_T̃ transfer (the d₁ = N_fac − 1 ≈ 3 loss in r8c's DtN extension dominates).
  - (iii) larger R₀.
  - (iv) 205's decaying row (non-deliverable).
- Status: constants **CLOSED (arb)**, conditional on r8c's odd/flux-free class being f₂'s class (the same mass projection as §2.1). **Z2_par = 2.66e3 is CLOSED (arb)** on that basis. Y_A itself remains **POD** (K_tr·Y_int, the ring→line trace map).

## Summary
| item | status | key numbers |
|---|---|---|
| 1 δ_p (parabolic) | **OPEN** (IND not converged beyond r ≈ 40; POD on R = 200 with spectral velocity) | δ_p ≈ 1.8–2.5 on r ≤ 40 (sup on the axis, where D_p ≡ r∂_r); r ∈ [40,100]: 2.5–26, grid-unstable because g is a 10–15% quadrature remainder |
| 1 C_τ, c, η_b, B | REDUCED to δ_p (arb) | δ_p 2.51: C_τ 6.80, c 0.759, η_b 6.25, B 1.04e5; δ_p 33: B 1.5e14. Skew kill holds for ln B < 61.9 (all rows) |
| 1 B vs NK norm | CONFIRMED | not in X; enters Γ₁/loop only via a skew term ≤ B²e^{−124} (≤ e^{−59}) |
| 2 ε_ell | REDUCED | Π = mass projection (n = 0; φ-index n = 1), ‖Π‖ = 1, routed to the Q border; c₂ 1.7321, c₄ 4.7434. **c_h = 1.2346** (1.0712 mixed-constant, 1.2991 withdrawn LkJ). ε_ell = 9.10e-3 D_τ + 1.640e-2 D + 1.42e-3 D_L → 0.0255 D at D_τ = D. Neumann defect 0.047; < 1 iff D_τ/D < 58 |
| 3 C_T̃ poly weight, Z2, Y | constants CLOSED (arb); Y POD | C_T̃^w = 4.10 at gap 0.15 (not 2.66). Threshold ε₀C_T̃ < ½ forces λ₀ ≥ 0.37 (C_T̃ 3.216, g 0.358). **Z2_par = 2.66e3** (205's 1.31e3 withdrawn). Y ≤ 3.59e-7(1−Z1)²(1−η) under DtN, which C3's 3.3e-7 meets only with Z1 ≈ η ≈ 0 and K_tr ≲ 1.09 (marginal) |

## Referee 212
Reruns (this referee, PPL_NU=2/65, PPL_D=1.3635): dh_arb.py, eell212.py, z2poly.py reproduce every tabulated number (c_h 1.23463/1.25000/1.07118; ε_ell coefficients 9.0956e-3/1.6401e-2/1.4165e-3; Z2_par 2656 at λ₀ 0.37, R 6.8; Y 3.589e-7). dp_parab.py N192 [20,40]: δ_p 1.780, r∂_r 2.597, argmax θ = 6.19 (near-axis), as stated.
| item | verdict | notes |
|---|---|---|
| 1.1 operator | ACCEPTED | ∂_τ at fixed η = y/√x is x∂ₓ + (y/2)∂_y; polar form (1−½sin²θ)r∂_r − ½sinθcosθ∂_θ re-derived. Cartesian components correct. |
| 1.2 δ_p data / non-convergence | ACCEPTED_WITH_NOTES | Quadrature-remainder explanation is plausible but not demonstrated (no run with stored spectral velocity). **Objection:** "converged value on r ≤ 40" is overstated: N192→N384 moves 1.78→2.51 ([20,40]) and 1.92→2.44 ([10,20]), i.e. 30–40%, and N96 is 4–5× off. Nothing is grid-converged; 1.8–2.5 is a range, not an estimate. Also, the pass condition is at r ∈ [R₀/2, R₀] and beyond, where no usable data exist; the r ≤ 40 value does not feed any constant. |
| 1.4 C_τ, c, η_b, B | ACCEPTED | Arithmetic checked (C_τ 6.798, c 0.7591 at δ_p 2.51). Skew kill: −133.9 + 2lnB + 10 < 0 ⇔ lnB < 61.95, correct. |
| 1.5 B out of X | ACCEPTED_WITH_NOTES | B only enters Γ₁/loop via a term ≤ poly·B²e^{−123.9} (e^{−101} at δ_p 2.51, e^{−59} at 33.4). The qualification (Lemma T sole consumer of the M[f₀]k₁ margin) is load-bearing and is a grep-level check, not a proof. For δ_p > ~60 (lnB > 61.9) the statement fails; δ_p is unbounded at present, so this is conditional on §1.3. |
| 2.1 projection | ACCEPTED_WITH_NOTES | Kernel of L is n = 0 (G), H-orthogonal projection h − (∫h/2√π)G correct (‖G‖²_H = 2√π). c₂ = √3, c₄ = √360/4 re-derived (max at n = 2). The ∫S̃ → Q-border routing and the leakc identification are asserted, not checked: stays OPEN. |
| 2.2 c_h = 1.2346 | ACCEPTED | Reproduced in arb; 1.0712 (mixed) and 1.2991 (withdrawn LkJ) correctly rejected. |
| 2.3 ε_ell | ACCEPTED | 0.02550 D at D_τ = D; D_τ/D < 58 − 0.156λ. Rows D_τ, D_L, T_x missing: REDUCED. |
| 3.1 C_T̃^w, threshold | ACCEPTED | k = εC/(1−εC) ≤ 1 ⇔ εC ≤ ½ is needed (for k > 1, (k−1)Q has no upper bound by y). C_T̃^w 4.10 at gap 0.15; λ₀ ≥ 0.37 (3.2161 < 3.2247). ε is largest at τ₀, so lever (i) is legitimate. |
| 3.2 Z2_par = 2.66e3 | ACCEPTED | 205's 1.31e3 used C_T̃ = 2.66 from a different weight: invalid mix; the overturn is correct. Z2_par is increasing in λ₀ on the admissible range, so 0.37 is the optimum of this route. CLOSED (arb) only conditional on f₂'s class = r8c's class. |
| 3.2 Y bound | ACCEPTED_WITH_NOTES | 3.59e-7(1−Z1)²(1−η) reproduced; vs C3's Y_int ≈ 3.3e-7 this is effectively a FAIL unless K_tr ≤ 1.09 with Z1, η ≈ 0. Treat as the binding group-A item. |
Final statuses: δ_p OPEN (no converged value anywhere; POD); C_τ/c/η_b/B REDUCED to δ_p; B∉X CONFIRMED (conditional on δ_p ≲ 60 and Lemma T sole consumer); ε_ell REDUCED; C_T̃^w, Z2_par = 2.66e3 CLOSED (arb, class-conditional); Y POD, marginal-to-failing.
