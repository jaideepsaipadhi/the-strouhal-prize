# 237 — Lemma BX without an open δ_p: linear/Lipschitz split, Grönwall tail lemma, sharper cell factor, far-field δ_p

Parameters: ν = 2/65, D = 1.3635, A = 2.19276, R₀ = 200, β = 13 (228), η_c = 31.6, a = 15.8, C_mv = 8.465, e^{−τ₀/2} = R₀^{−½} = 0.0707107, λ₁ = −0.0058584 − 0.4363858i.
Inputs: 199 §5 + Ref., 205 §3 + Ref., 212 §1 + Ref., 218 §2.1, 221 §2 + Ref., 228 + Ref.; A_ROUND4 l.1578–1623 (R13 D_p), l.1800–1810 (R15 coefficients), l.1866–1874 (R16), l.2193–2245 (R19 4a/4b + Ref. 19).
Scripts (scratchpad `a237/`, all < 5 min single-thread):
`bx237.py` (mpmath 30 dps, 0.005/0.02 grids: B_lin, Grönwall B_Lip(δ_p)), `drift237.py`, `drift_static.py` (float: drift-reading variant),
`dpmodel.py` (float: δ_p of the Oseen k = 1 far field), `dtmodel.py` (float: δ_τ^q of the same), `dp_ext.py` (float: δ_p, δ_τ^q on x ≥ R from an orbit's k = 1 trace; POD tool).

Problem (221 §2.5, 228 §3.2): BX's skew kill needs ln B < 57.76; B = e^{0.2η_b²}C_mv·Mf(m) with η_b forced up by c = 0.0707(1.931 + 2.007 + C_τ), C_τ = 1.931(1+δ_p) + 0.02,
so ln B ≈ 0.70·δ_p + 9.9 and the lemma holds only for δ_p ≲ 64; δ_p has no certified bound.
Answer below: (b) removes δ_p from every *linear* constant and makes it enter the Lipschitz use only through a Grönwall factor (slope 0.29 instead of 0.70);
(c) raises the threshold; (a) shows the actual far-field δ_p is ≈ 2.5–3.5, and that it must be computed on x ≥ R₀ (outside the R = 200 box) by exterior extension.

## 1. Linear/Lipschitz split: δ_p leaves Γ₁, loop, b0_A, η_k. Status: **CLOSED (mpmath grid) given (H7); C_mv(η_b = 4.86) to recheck**

### 1.1 Where c lives
- c is the size of the M[f₀]k₁ coefficient terms (−f₀k₁, f₀k₁_τ, drift k₁′∫₀^η f₀_τ; A_ROUND4 l.1807). C_τ (hence δ_p) enters only through the drift.
- Ref. 19 (l.2231–2233, accepted): "for the LINEAR inverse (Γ-chain) the M[f₀]k₁ coefficients do not belong to DF(x̄)^{−1}; they enter only D²F".
  So Lemma T has two uses: **T_lin** (margin without c) and **T_Lip** (margin with c), as 212 §1.5 and BX step 4 already distinguish.
- BX step 1 (Γ₁), step 2 (loop), step 3 (b0_A, A_norm), step 8 (η_k) are linear constants → they need only T_lin.
- (H7) := Ref. 19's routing: the orbit's own f₀[x̄] coefficients are counted in Z2/Lip_DF (quadratic structure), not in the Γ-chain. This is the chain's accepted reading; not re-audited here.

### 1.2 B_lin (δ_p-free; `bx237.py`, exact-geometry margin of 228 §3.1 with c = 0)
m₀(η) = (x/r)β[d(1 − 2νβ) + ν]·x|_{x=R₀} − 1 − βA√ν·η e^{−η²/4}, d = R₀(√(1 + νη²/R₀) − 1).

| quantity | value |
|---|---|
| η_b* | **4.855** |
| m | 0.2726 |
| Mf(m) | 3.680 |
| **B_lin = e^{0.2η_b²}·C_mv·Mf** | **3.474e3, ln B_lin = 8.15** |
| skew in Γ₁ (228 conservative constant e^{−115.5+2lnB}) | **P·e^{−99.2}** (P ≤ e²) |

- **Consequence.** Γ₁, loop ≤ 0.80, b0_A, A_norm, η_k are independent of δ_p, for every δ_p. BX's conclusion for them holds unconditionally (given (H1)–(H3), (H5), (H6), (H7)).
- Caveat: C_mv was computed for the cutoff window [η_b − 3, η_b] at η_b ≈ 5.58. At η_b = 4.855 the window moves inward, so C_mv(4.855) must be recomputed (205 (ii) grid).
  If it is larger, choose η_b = 5.58 instead: then B_lin ≤ 2.03e4 (199 §5 value, which has c = 0.42 built in, so it is conservative). The δ_p-freeness is unaffected either way.

## 2. Grönwall tail lemma: δ_p enters B_Lip only through e^{2c}. Status: **Lemma PROVED; constants CLOSED (mpmath grid); drift structure OPEN (see 2.4)**

### 2.1 Statement
**Lemma T_G.** Suppose on D = {x ≥ R₀, |η| ≥ η_b}, per unit τ, the barrier inequality holds in the form
  (1 − ε_f(τ))∂_τ-coefficient, rate ≥ m(η) − c(τ), with c(τ) = c·e^{−(τ−τ₀)/2}, ε_f(τ) = ε_f e^{−(τ−τ₀)/2}, ε_f = 0.0707·sup|f₀| = 0.1365 < 1,
and m(η) ≥ m* := m₀(η_b) > 0 on D. Let θ ∈ [0, 1). Then
  |ω_{k1}| ≤ B_Lip·N·e^{−β(r−x₁)},  B_Lip = e^{0.2η_b²}·C_mv·Mf((1−θ)m*)·e^{G(ĉ, θm*)}/(1 − ε_f),
  ĉ = c/(1 − ε_f) + ε_f m*,  G(c, μ) := ∫₀^∞(c e^{−s/2} − μ)₊ds = 2c − 2μ − 2μ ln(c/μ) (c > μ), 0 otherwise.
In particular G ≤ 2ĉ, so **ln B_Lip ≤ ln B_lin(θ) + 2c/(1−ε_f) + O(1)**: δ_p enters with slope 2·0.0707·1.931/(1−ε_f) = 0.316 (0.29 after the θ-optimisation), not 5·0.0707·1.931 = 0.68.

### 2.2 Proof
1. Divide the k₁ equation by (1 − ε_f(τ)) ≥ 1 − ε_f > 0 (the f₀k₁_τ coefficient). The base margin becomes m(η)/(1 + ε_f(τ)) ≥ m*(1 − ε_f(τ)) on D, since m(η) ≥ m*.
   The zero-order/drift coefficient becomes ≤ c(τ)/(1 − ε_f). The source becomes ≤ s/(1 − ε_f). Net rate ≥ (1 − θ)m* + [θm* − ĉ e^{−(τ−τ₀)/2}].
2. Put E(τ) := exp∫_{τ₀}^τ(ĉ e^{−(σ−τ₀)/2} − θm*)₊dσ, so 1 ≤ E ≤ e^{G(ĉ, θm*)}, E non-decreasing.
3. Put M(τ) := E(τ)[K₀ + J(τ)] with K₀ = max(m₀-trace, e^{0.2η_b²}C_mv m_core) and J′ = −(1−θ)m*J + s/((1−ε_f)E), J(τ₀) = 0.
   Then M′ = (E′/E)M + EJ′ ≥ −[(1−θ)m* + θm* − ĉe^{−(τ−τ₀)/2}]M + s/(1−ε_f), because (E′/E) ≥ ĉe^{−(τ−τ₀)/2} − θm* and −(1−θ)m*EJ ≥ −(1−θ)m*M (K₀ ≥ 0).
   So Ψ = M(τ)e^{−βd} is a supersolution on D (same computation as Lemma T, rate replaced by the τ-dependent one).
4. Boundary: M ≥ E·K₀ ≥ K₀ dominates the data on x = R₀ and on |η| = η_b. Maximum principle (Phragmén–Lindelöf, ω bounded) as in Lemma T.
5. Size: J ≤ Mf((1−θ)m*)·sup_win‖s‖/(1−ε_f) (window Duhamel, E ≥ 1), or s/((1−θ)m*(1−ε_f)) pointwise. Hence M ≤ e^{G}·(K₀ + J), which is ≤ B_Lip·N with N the first-level data norm. ∎
- Why this beats raising η_b: absorbing c pointwise costs 0.2η_b² ≈ 0.2·c/0.04 = 5c in ln B; Grönwall costs ≤ 2c, because c(τ) carries e^{−τ/2} (it is e^{−τ/2}M[f₀]) and ∫e^{−s/2}ds = 2.
- ε_f (the f₀k₁_τ coefficient, "> 0" in R15 and not used) is now used explicitly. If the chain's c already contains it, this double-counts (conservative).

### 2.3 Table (`bx237.py`; flat-c convention of 205/212/228; exact margin; θ optimised on a 0.05 grid)

| δ_p | c | η_b | m* | θ | **ln B_Lip (237)** | ln B (228, static) |
|---|---|---|---|---|---|---|
| 1.78 | 0.659 | 4.98 | 0.338 | 0.30 | **9.68** | 11.10 |
| 2.51 | 0.759 | 5.00 | 0.348 | 0.30 | **9.89** | 11.59 |
| 10.3 | 1.823 | 5.20 | 0.447 | 0.50 | **12.07** | 16.97 |
| 33.4 | 4.977 | 5.66 | 0.666 | 0.70 | **18.72** | 33.14 |
| 64.1 | 9.169 | 6.28 | 0.968 | 0.80 | **27.69** | 55.10 |
| 100 | 14.07 | 6.96 | 1.325 | 0.85 | 38.24 | — |
| 150 | 20.90 | 7.92 | 1.889 | 0.90 | 52.95 | — |
| 200 | 27.73 | 8.62 | 2.345 | 0.90 | 67.70 | — |

- Slope ≈ 0.295 per unit δ_p (228: 0.70). C_mv(η_b) growth: η_b ≤ 8.6 here, so ≤ +0.3 in ln B (205 (ii)).
- **Validity of the Lipschitz skew kill (ln B_Lip < 57.76, 228 conservative cell): δ_p ≤ 166.** With §3's cell factor (ln B < 64.0): **δ_p ≤ 187**.

### 2.4 Flag: the drift coefficient is η-dependent (**OPEN, audit item; affects 212/228 as well**)
- A_ROUND4 l.1808: the drift acts on the barrier as |b|·2βη Ψ (in η-units 0.4|b||η|), with b = e^{−τ/2}∫₀^η f₀_τ. It is **not** a flat coefficient.
  205/212/228 (and §2.3) subtract a flat c. The chain never wrote a line that bounds the drift flatly.
- If the drift is 0.4κ_d|η|e^{−(τ−τ₀)/2} with κ_d = 0.0707·C_τ (**assumption**: sup_η|∫₀^η f₀_τ| ≤ C_τ, not proved; C_τ bounds sup|f₀_τ|, not its η-integral):

| δ_p | static (212/228 method) ln B | Grönwall (T_G, rate inf over η each τ; `drift237.py`) ln B |
|---|---|---|
| 2.51 | 17.03 (η_b 8.05) | **10.92** |
| 10.3 | 65.33 (η_b 17.45): **fails 57.76** | **16.68** |
| 33.4 | no admissible η_b ≤ 60 | **54.39** (passes 57.76 by 3.4) |
| 64.1 | — | 152.9 (fails) |

- Under the drift reading the static method already fails at δ_p ≈ 10. T_G extends it to δ_p ≈ 34 (≈ 37 with §3). Here the loss is quadratic in κ_d: at each τ, the worst η is ≈ 5κ_d e^{−(τ−τ₀)/2}.
- **To close:** (i) write the M[f₀]k₁ drift bound line by line (flat vs 0.4|η|); (ii) if it is η-linear, bound κ_d := e^{−τ₀/2}sup_{τ,η}|∫₀^η f₀_τ| by the K4/K5 slice lemmas (f₀_τ ~ η^{−4} tail).
  The flux identity ∫_{−∞}^{∞}f₀_τ = d/dτ(mass) makes the large-η limit of b a data moment, not C_τ·η_core.
- Either way the far-field δ_p (§4, ≈ 3) passes both readings.

## 3. Sharper cell factor (option (c)). Status: **REDUCED** (C_g unquantified; x = R₀ edge cells)
- The φ′ bound uses interior gradient estimates on **parabolic** cells (Ref. 19 4b): y-size ρ, x-extent ρ²/ν.
- Take the cell **backward** in x: Q = [x − ρ²/ν, x] × [y − ρ, y + ρ].
  On x ≥ R₀ we have ∂_x d = x/r − 1 ≤ 0, so e^{−βd} is **smaller** at smaller x and the x-direction barrier ratio is ≤ 1. The y-direction ratio is ≤ e^{βρ|∂_y d|} ≤ e^{βρ}.
  So the cell factor is e^{βρ}, not e^{βρ√2} (228 Ref.'s |∇d| ≤ √2 used an isotropic cell).
- With ρ = 1/β the factor is e¹, at a gradient cost C_g/ρ = 13C_g.
  Threshold: 2 ln B − 133.9 + 1 + ln(13C_g) < 0 ⇔ **ln B < 64.0** at C_g = 10 (64.6 at C_g = 3). Compare 57.76 (228) and 60.45 (e^{13}).
  With 228's recomputed −135.52 instead of 199's −133.9: +0.8.
- Open pieces:
  - C_g, the parabolic interior-gradient constant for L_O at Péclet |U|ρ/ν ≤ 2.5, is not computed (Ref. 19: O(1–10)/ρ).
  - Cells with x − ρ²/ν < R₀ (a strip of width 0.19) must use the trace datum (m₀, Gaussian by φ₁(τ₀) = 0) instead.
- This is a modest gain (+6 in ln B). §2 is the real lever.

## 4. The row itself: far-field δ_p (option (a)). Status: **IND (model + extension of R = 100 traces); rigorous version REDUCED to the exterior-extension certificate**

### 4.1 Where δ_p lives, and why it is O(1)
- ‖h‖_e = sup_{**r ≥ R₀**} min(W⁴, Ŵ⁵V²)|h| (205 §3.1). So δ_p is an **exterior** quantity. The R = 100 dump values 1.8–26 on r ≤ 100 (212 §1.2) are not the row.
  Neither is any r ≤ 200 value of the R = 200 orbit. They are only a matching check.
- Structure: g = 2Re(ω̄₁u₁^⊥). In the wake, ω₁, u₁ ∝ e^{λ₁x}. The oscillating phases e^{∓iax} **cancel** in the k = 0 product, so g = |A(x)|²Q(η; a√(νx)), with |A|² ∝ e^{2Re λ₁ x}x^{−½}.
  D_p = ∂_τ at fixed η gives D_p g = [2Re λ₁·x + O(1)]g + |A|²·(s/2)∂_sQ. The multiplier grows only like 2|Re λ₁|x = 0.0117x, and g_e decays like e^{−0.0117x}·poly.
  So sup g_e sits near x = R₀, and δ_p ≈ 2|Re λ₁|R₀ + O(1) = 2.34 + O(1). No O(aR₀) = O(87) phase factor survives.
- Off-wake: ω₁ ≲ e^{−(r−x)/(2ν)} (Gaussian in η, e^{−3250} laterally at r = R₀). The D_p multiplier βr/2 there is harmless.

### 4.2 Model: whole-plane time-harmonic Oseen k = 1 wake (`dpmodel.py`, `dtmodel.py`)
ω̂(x,k) = e^{λ(k)x}·e^{−(kw)²/2}, λ(k) = (1 − √(1 + 4ν(iΩ + νk²)))/(2ν) (λ(0) = λ₁ ✓). ψ̂ = ω̂/(k² − λ²), with the potential-dipole part dropped (|u| ~ F/(Ωr²)).
The weight is exactly that of dp_parab.py. The sup is over x ∈ [200, 8000] and |y| ≤ Zη√(νx).

| source width w | δ_p (x ≥ 200) | argmax | stable in (L, N) = (800, 8192)/(1600, 16384), Z = 8/12/16/20 |
|---|---|---|---|
| 0 | **3.47** | x = 200, η ≈ 1.1 | yes (3.4715 both) |
| 1 / 3 / 6 | 3.40 / 3.10 / 2.90 | x = 200 | — |
- Slice ratio ‖D_p g(x,·)‖_e/‖g(x,·)‖_e = 3.47, 4.71, 7.13, 13.1, 24.8, 48.3 at x = 200, 300, 500, 1000, 2000, 4000. This is **≈ 0.0117x + 1.1**, matching 2|Re λ₁| = 0.01172. The sup of the ratio is set by x = R₀, since g_e/sup = 2.8e-4 at x = 1000.
- **δ_τ^q = ‖(D_p + 2)q‖_e/‖q‖_e = 1.40** (q = curl g, w = 0). This is the 218 D_τ row: D_τ ≈ 1.4 D̂, so the ε_ell Neumann condition D_τ/D < 58 (212 §2.3) has ×40 margin.

### 4.3 Extension of real traces (`dp_ext.py` on the R = 100 dumps, trace at r = 100, |θ| ≤ 0.35, exact Oseen y-Fourier extension to x ≥ 100)

| grid | δ_p (x ≥ R) | δ_p (x ≥ R+10) | (x ≥ R+50) | δ_τ^q (x ≥ R+10 / R+25 / R+50) |
|---|---|---|---|---|
| N384 | 3.48 | **2.463** | 2.639 | 2.58 / 1.70 / 1.44 |
| N192 | 7.37 | **2.472** | 2.626 | 2.79 / 1.57 / 1.39 |
| N96 | 9.09 | — | — | — |
- Beyond x ≥ R + 10 the grids agree to 0.4%. The [R, R+10] layer (3.5–9.1; δ_τ^q up to 3.9e3 at x = R) is grid-dependent, so it comes from the trace (interpolated circle→line data with high-k content that e^{−νk²(x−R)} kills in ~10 units).
  It is not physics. A certified trace (spectral, smooth) must remove it, or the row must be defined on x ≥ R₀ + ℓ with the [R₀, R₀ + ℓ] strip handled as boundary data.
- Deficit coupling (221 §1.3): it changes the envelope rate by ρ_E ≤ 4.1e-3 at R₀, i.e. adds ≤ 2ρ_E R₀ ≈ 1.6 to the multiplier. **Planning value: δ_p ≲ 5, δ_τ^q ≲ 3.**
  That is 33× below the §2.3 threshold (166) and 7× below the drift-reading threshold (34).

### 4.4 A-priori lemma (what can be proved, and what it needs)
**Lemma DP (shape).** Suppose on x ≥ R₀ the k = ±1 fields are the time-harmonic Oseen extension of the trace ω₁(R₀,·), plus a remainder ρ with ‖ρ‖ ≤ ϱ in the product norm (deficit coupling; 221 M(x); k ≥ 2 harmonics). Then
  δ_p ≤ [δ_p^{ext}·‖g^{ext}‖_e + C_D ϱ]/[‖g^{ext}‖_e − C ϱ],
where δ_p^{ext} and ‖g^{ext}‖_e are explicit functionals of the trace (Fourier integrals with the exact symbol λ(k); rigorous by arb quadrature of ∫e^{λ(k)(x−R₀)}ω̂₁(k)…dk, and a sup in x reduced to [R₀, R₀ + X] by the e^{2Re λ₁ x} envelope).
- Status: the formula is exact algebra. δ_p^{ext} is **IND** (§4.3). ϱ, C, C_D are **OPEN**: they need the k ≠ 0 exterior inverse outputs (ASM X̂ rows, D_p G_k, 212 §1.2 flag).
- The denominator needs a **lower** bound on ‖g‖_e. That is available only from the certified orbit (a computed enclosure), not a priori.

## 5. What the orbit must certify (**POD**)
1. **Exterior δ_p, δ_τ^q from the R = 200 k = 1 trace** (the actual rows).
   Per grid, dump npz keys xi, th, OM1 (complex), Om, as in the R = 100 dumps; x = R₀ = outer radius:
   ```
   cd /root/cyl/prod/final_proof/scripts
   for f in db_orbit_R200_<gridA>.npz db_orbit_R200_<gridB>.npz; do
     OMP_NUM_THREADS=1 python3 <scratch>/a237/dp_ext.py $f 200 0.35 1600 16384
     OMP_NUM_THREADS=1 python3 <scratch>/a237/dp_ext.py $f 200 0.25 1600 16384   # trace-sector sensitivity
   done
   ```
   (~2 min each.) It prints δ_p and δ_τ^q on x ≥ R, R+10, R+25, R+50, R+100.
   **Pass:** two grids agree to 5% on x ≥ R₀ + 10, and δ_p ≤ 20, δ_τ^q ≤ 10 (thresholds with ×8 margin to §2.3/§2.4). Also report the [R₀, R₀+10] values.
   If they exceed the x ≥ R₀ + 10 values by > 2×, the trace is rough: re-export ω₁ on the line x = R₀ from the spectral representation (no circle interpolation).
2. **Matching check inside the box, with spectral velocity** (212 §1.3 command, velocity from the Chebyshev/Fourier ψ₁, not ξ-FD):
   `for b in "150 200" "100 150"; do python3 <scratch>/a212/dp_parab.py db_orbit_R200_<grid>.npz $b; SECTOR=0.5 python3 <scratch>/a212/dp_parab.py db_orbit_R200_<grid>.npz $b; done`
   The expected wake-sector value at r ∈ [150, 200] is ≈ 3 (model slice ratio 0.0117r + 1.1 ≈ 2.9–3.5). A lateral argmax (θ ≈ π/2) means velocity-reconstruction noise, as in 212.
3. **Rigorous version (later):** arb Fourier extension of the certified trace enclosure (Lemma DP numerator/denominator) + ϱ from the k ≠ 0 exterior inverse. Not scripted here.

## Summary
| item | result | status |
|---|---|---|
| 1 split | Γ₁, loop, b0_A, A_norm, η_k use T_lin: **B_lin = 3.47e3 (ln 8.15), δ_p-free**; skew ≤ P e^{−99.2} | CLOSED (mpmath) given (H7) = Ref. 19 routing; C_mv(4.855) recheck (fallback η_b 5.58, B ≤ 2.03e4) |
| 2 T_G | c enters as e^{2c/(1−ε_f)}: ln B_Lip = 9.9 (δ_p 2.51), 18.7 (33.4), 27.7 (64.1); slope 0.295 (was 0.70) | Lemma PROVED; table CLOSED (mpmath grid) |
| 2 BX range (Lipschitz use only) | δ_p ≤ **166** (cell √2), ≤ **187** (backward cell, C_g ≤ 10) | CLOSED under flat-c convention |
| 2.4 drift | if the drift is η-linear (A_ROUND4 l.1808), static 212/228 fails at δ_p ≈ 10; T_G gives δ_p ≤ **34** (≈ 37 with §3) | OPEN audit (affects 212/228 too); κ_d ≤ 0.0707 C_τ assumed |
| 3 cell | backward parabolic cell: e^{βρ}, threshold ln B < 64.0 (C_g = 10) | REDUCED (C_g, x = R₀ strip) |
| 4 δ_p model | Oseen k = 1 far field: **δ_p = 3.47** (2.90–3.47 over source width), slice ratio ≈ 0.0117x + 1.1; **δ_τ^q = 1.40** | IND |
| 4 extension of R = 100 traces | δ_p **2.46–2.47** on x ≥ R+10 (grids agree 0.4%); δ_τ^q 1.4–2.8; the [R, R+10] layer is trace noise | IND |
| 4 a-priori | Lemma DP (trace extension + remainder ϱ) | REDUCED to the exterior k ≠ 0 certificate (ϱ, lower bound on ‖g‖_e) |
| 5 orbit rows | dp_ext.py on R = 200 traces (2 grids); pass δ_p ≤ 20, δ_τ^q ≤ 10 on x ≥ R₀+10 | POD |
Net: B no longer depends on δ_p in any linear constant. In the Lipschitz use, BX holds for δ_p ≤ 166 (flat c) or ≤ 34 (η-linear drift), against a far-field value ≈ 2.5–3.5 (≲ 5 with deficit coupling).
02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 234/235/236/237 (on 237)
- **(H7) routing verified in text:** A_ROUND4 l.1807–1809 ("NOT forcing … LINEAR lower-order coefficients … belong to Z2 only") and l.2231–2233 (Ref. 19 4a). **Hostile note:** if f₀ is the *orbit's* mean-deficit coefficient (234: f₀ ⊃ A·G, size 2.2), then M[f₀]k₁ is linear in the unknown and belongs to DF(x̄) − L₀, i.e. **Z1**, not Z2. If f₀ is part of the unknown, the ball radius must contain an O(1) f₀. That is incompatible with the Y ~ 6e-7 budget. The split survives only if "Z2/Lip_DF" means an r-independent Lip/Z1-type term. That is how T_Lip is used, but the chain should say which one. **(H7): PLAUSIBLE, labelling to fix.**
- **Lemma T_G: PROOF CHECKED.** Step 3: M′ ≥ [E′/E − (1−θ)m*]M + s ≥ −(m* − ĉe^{−(τ−τ₀)/2})M + s ✓. G closed form ✓. ∫e^{−s/2} = 2 is the only integrability used ✓. Division by the ∂_τ coefficient ∈ [1−ε_f, 1+ε_f] ✓. But ε_f = 0.0707·1.931 is per-‖q‖_e. In absolute units (234 E: F₀ 2.74) ε_f = 0.194; the rigorous route gives 0.649. That is harmless in the formula (1/(1−ε_f) ≤ 2.85), but the table must be redone.
- **Drift flag (§2.4): CONFIRMED as an error in 205/212/228.** In the β = 13 barrier e^{−βd}, ∂_η(βd) ≈ βνη = 0.4η. So the drift costs 0.4|b||η| per unit, and l.1808 writes exactly that. Nobody wrote a flat bound. **It does not break the margin table at the planning δ_p:** at 2.51, static 17.03 < 57.76 and T_G 10.92. It shrinks the static range to δ_p ≲ 10. **Correction to the assumption:** κ_d/0.0707 is exactly 234's row B₀ = sup|∫₀^η f_τ|: IND 1.33, rigorous route 23.2. B₀ = 23.2 corresponds to C_τ ≈ 23 (δ_p-equivalent ≈ 11). That passes under T_G (between 16.7 and 54.4 in the §2.4 table) and fails under static. So **T_G is needed**, and the fixed κ_d source is 234's B₀ row, not C_τ.
- Cell factor: the backward-cell argument (∂ₓd ≤ 0) is correct. C_g is open. REDUCED ✓.
- δ_p ≲ 5: the model and extension are consistent (2.46–3.47). The [R₀, R₀+10] layer is trace noise, so a certified smooth trace is needed. IND/POD as stated.
- **Net:** BX is δ_p-robust at IND level under both readings, **provided** T_G replaces the static margin and κ_d comes from B₀. Status REDUCED (H7 labelling, κ_d, C_g, C_mv(4.855), POD rows).
