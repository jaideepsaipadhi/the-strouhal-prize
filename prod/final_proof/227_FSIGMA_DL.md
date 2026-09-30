# 227. Group A: the f_σ column; sup|∂²f₀|, sup|∂³f₀| and C_q (quadratic D_L); f-class C_LT in arb; final D_L, ε_ell, Neumann defect

Parameters as 212/218: Re 65, ν = 2/65, D = 1.3635, R₀ = 200, a = 1/(2ν) = 16.25, ε₀ = 0.1550518, e^{−τ₀/2} = R₀^{−1/2} = 0.0707107.
Chain inputs (212/218/199): c_h 1.23463, m3 = 20.769 D + 11.253 D_τ, LkJ 4.66896, c_G 1.14 (IND), Γ_win 1.8364 (IND), ε_ell = 9.0956e-3 D_τ + 1.6401e-2 D + 1.4165e-3 D_L + (ν/R₀)T_x (212, arb coefficients).
Scripts (scratchpad `a227/`, OMP_NUM_THREADS=1, env PPL_NU=0.03076923076923077 PPL_D=1.3635):
- `kern227.py` (arb, 1 s): kernel constants for sup|∂^k f₀|, k = 0..3; writes `kern227.json`.
- `fsig227.py` (arb, 2 s): f_σ profile constants.
- `gamrows.py` (float, IND): data-smoothness rows γ_j. Run: `cd final_proof/scripts; python3 <a227>/gamrows.py db_orbit_R100_<grid>.npz xmin rmax`.
- `eell227.py` (float assembly on arb coefficients): D_L and the ε_ell/Neumann table.
- `re65/agrp_CL.py NN` (arb, unmodified): f-class C_LT. NN 80: 18 s; NN 160: 112 s. Outputs `a227/CL80.txt`, `a227/CL160.txt`.

## 1. The f_σ column. Status: definition **CLOSED**; constants **CLOSED (arb)**; sup contributions **REDUCED** to existing rows; linear Z-effect **already in a** (φ-leak); quadratic part **REDUCED** (formula level); off-sector weighted bound **OPEN**

### 1.1 Definition
Mass trajectory (218 (M)): 2√π μ(τ) = 𝓑(τ) − 𝓑(τ₀), with 𝓑 = 2ε∫G(f₁ + f₂)dη + 𝒩.
Flux convention: ∫f dη = ν^{−1/2}∫u dy (f = √x u, ∂_η = √(νx)∂_y). So the target physical flux is F(x) := 2√(πν) μ(τ(x)), with F(R₀) = 0.

**Definition.** u_σ := ∫_{R₀}^∞ σ(s) Φ(x − s, y) ds, the exact-Oseen field of a line source on the wake axis, where
- σ := F′ − νF″ on x ≥ R₀,
- Φ is the whole-plane Oseen kernel, (∂₁ − νΔ)Φ = δ,
- f_σ := √x u_σ.

**Mass (exact).** The slice flux m(t) := ∫Φ(t,y)dy solves m′ − νm″ = δ. So m = 1 for t > 0 and m = e^{t/ν} for t < 0. Hence Ψ(x) := ∫u_σ dy solves Ψ′ − νΨ″ = σ = F′ − νF″ on x > R₀. The difference Ψ − F is bounded and solves the homogeneous equation, so it is a constant:
  Ψ − F ≡ c_σ := ∫σ(s)e^{−(s−R₀)/ν} ds = νF′(R₀) + O(ν²F″).
- c_σ is a **constant flux**, so it is absorbed into the border unknown Q (218 (B)). It does not enter the H-unknown.
- Size: |c_σ| ≤ ν·2√(πν)|μ′(τ₀)|/R₀ (1 + O(ν/R₀)) ≈ 1.7e-5 |μ′(τ₀)|.

**Hence ∫f_σ dη = 2√π μ(τ) + ν^{−1/2}c_σ exactly.** f_σ pays no E_ell, because it is exact Oseen.

**Profile.** f_σ = μG + r_σ.
- μG solves the OU/BL equation exactly with source μ′G (LG = 0).
- r_σ is the exact-Oseen/BL defect of μG. It solves the k₁-type equation forced by E_ell(μG) = (ν/x)[μ″G + 2μ′G″ − μ′G + μG⁗] (218 §1.4).
- Hence ‖r_σ‖_J ≤ Γ_win/(1 − defect) · (ν/R₀)[‖G⁗‖|μ|_J + (2‖G″‖ + ‖G‖)|μ′|_J + ‖G‖|μ″|_J].
- 218's planning value for that bracket is ≈ 2.9e-3 D (it uses the Re-50 m2), giving **‖r_σ‖_J ≲ 1.9e-2 D at defect 0.72**. This is planning only: |μ″| needs f_ττ (the m3 row).

### 1.2 Constants (arb, `fsig227.py`)
| quantity | value |
|---|---|
| ‖G‖_H = (2√π)^{1/2} | 1.88279 |
| ‖G²‖_H = ‖e^{−η²/2}‖_H | 1.43061 |
| ‖T₀G‖_H, T₀G = G² + (η/2)G√π erf(η/2) | 2.82773 |
| k: \|μ\| ≤ ε k ‖f₁ + f₂‖ (Cauchy–Schwarz on ∫G h = ⟨h, e^{−η²/2}⟩_H) | **0.80714** |
| sup\|G^{(j)}\|, j = 0..3 | 1, 0.42888, 0.5, 0.48795 |

Bounds on μ:
- Linear: |μ(τ)| ≤ k[ε(τ)‖f(τ)‖ + ε₀‖f₂(τ₀)‖], using f₁(τ₀) = 0.
- τ-derivative: |μ′|_J ≤ εk(‖f_τ‖_J + ½‖f‖_J).
- Quadratic: + |𝒩|/2√π.
- For f₂ (polynomial weight w) the constant is k_w = (∫e^{−η²/2}/w)^{1/2}/√π. It is not computed separately; on r8c's weight it equals k up to the Gaussian-core cut-off. **Minor, OPEN.**

Pointwise-in-τ: sup_τ‖k₁‖ ≤ (‖k‖_J² + 2‖k‖_J‖k_τ‖_J)^{1/2} ≤ D(n0² + 2n0(LkJ + 1))^{1/2} = **7.48 D**. So
  **|μ|_∞ ≤ ε₀k · 7.48 D = 0.936 D** (linear f₁ part; + f₂ part, which is quadratic).

### 1.3 Free-part list (new column)
| item | bound | status |
|---|---|---|
| sup\|∂^j f_σ\| | ≤ \|μ\|_∞ sup\|G^{(j)}\| + sup\|∂^j r_σ\| = 0.936D·(1, 0.429, 0.5, 0.488) + r_σ | REDUCED (r_σ only in window-H, planning; its sup needs an H¹ embedding row) |
| sup_S W\|u_σ\| (sector) | ≤ secfac(η_s = 6)·sup\|f_σ\| (f0off's sector factor applies verbatim) | REDUCED |
| off-sector / upstream W\|u_σ\| | axis sources at x ≥ R₀ ⇒ e^{−a d} decay (Φ(t<0) mass e^{−\|t\|/ν}) | **OPEN** (not computed; expected negligible) |
| border | c_σ → Q | CLOSED |

- Relative to f₀: in units ‖q‖_e = 1, 0.936 D ≤ 0.936·D̂ = 0.352 ‖q‖_e, against sup|f₀| = 1.931.
- So f_σ is an **18% addition** to sup f₀ in the worst case. This is not negligible for C_mv / C_τ-type sups: they must be recomputed with sup|f₀| + sup|f_σ| once the rows are fixed.

### 1.4 Effect on the Z-bounds
**Linear (Z1-type, inside group A).** εMf_σ = ε(μ′T₀G − μG²) + εMr_σ enters the k₁ forcing linearly in the unknown.
- This is **exactly the φ₁-leak mechanism** already in the loop constant: agrp_phi's l = leakc·lT1/(1 − ε₀T̄) is (mass generated) × (L-norm of T̃ on the flux mode). Its contribution to a is ε₀²l/(1 − ε₀C_L̃) = **0.0560** (arb). So there is **no new Z1 term**.
- Cross-check in f-units (different norm, not used): ‖εM(μG)‖_J ≤ ε₀²k[‖T₀G‖(r_τ + ½) + ‖G²‖]‖f‖_J = 0.110 / 0.165 / 0.275 ‖f‖_J at r_τ = ‖f_τ‖/‖f‖ = 1/2/4. Same order as the leak, so it is consistent.
- Caveat: the identification is structural (same mode, same operator). A line-by-line match of agrp_phi's l to εM(μG) in φ-units is **not done**.

**Quadratic (Z2).** μ_quad = 𝒩/2√π, with 𝒩 = c_N e^{−τ/2}∫(quadratic) (218 table, last-but-one row). Plus the f₂-part of μ.
- It enters Z2 through sup|f_σ,quad| ≤ |𝒩|_∞/2√π and εM(μ_quad G).
- Order: R₀^{−1/2}·(quadratic norm) ≈ 0.07 × (k₁, f₀ products).
- **REDUCED (formula level).** It is a sub-leading addition to the existing Z2 = 2.68e3 (Z2 is dominated by Z2_par).

## 2. sup|∂²f₀|, sup|∂³f₀| (exact Oseen, whole-plane + half-plane Poisson). Status: kernel constants **CLOSED (arb)**; F₂, F₃ **REDUCED** to the data rows γ₁, γ₂ (IND) and trace rows S^{(2)}, S^{(3)} (interior certificate)

### 2.1 Lemma (subordination; exact)
- Φ(t,y) = ∫₀^∞(4πνs)^{−1}e^{−(t−s)²/(4νs)}e^{−y²/(4νs)} ds. Proof: d/ds p(z − se₁, νs) = (−∂₁ + νΔ)p, integrated over s gives (∂₁ − νΔ)Φ = δ.
- K_c(t,y) = ∫₀^∞(4πνs)^{−1}(t/s)e^{−(t−s)²/(4νs)}e^{−y²/(4νs)} ds. This is 2ν e^{at}(−∂_t)(e^{−at}Φ) = (at/π)e^{at}K₁(ar)/r, r8a's kernel.
- With ∫s^{p−1}e^{−A/s−Bs}ds = 2(A/B)^{p/2}K_p(2√(AB)) and c_k := sup|∂_s^k e^{−s²}| = (1, √(2/e), 2, 3.90357):
  - sup_y|∂_y^kΦ(t,·)| ≤ c_k(4πν)^{−1}(4ν)^{−k/2}·2t^{−k/2}e^{at}K_{k/2}(at). This is exact at y = 0 for k = 0, 2.
  - sup_y|∂_y^kK_c(t,·)| ≤ c_k(4πν)^{−1}(4ν)^{−k/2}·2t^{−k/2}e^{at}K_{1+k/2}(at).
  - ‖∂_yΦ(t,·)‖_{L¹} ≤ e^{at}K₀(a|t|)/(πν) for t > 0, and e^{−a|t|}K₀(a|t|)/(πν) for t < 0.

### 2.2 Pieces (∂_η^k f₀ = √x(νx)^{k/2}∂_y^k u₀)
- **wp far** (sources at x < X/2): √X(νX)^{k/2} · sup|∂^kΦ(X/2)| · M_tot′.
- **wp near** (sources at x ≥ X/2, upstream included): one derivative on the kernel (L¹), k − 1 on the data.
  - Uses ∫₀^{X/2}e^{at}K₀ ≤ √(2π(X/2)/a) (since √z e^zK₀(z) ≤ √(π/2)) and ∫₀^∞e^{−az}K₀(az)dz = 1/a.
  - Data row **γ_j := sup_{x ≥ X/2}(νx)^{j/2} e_w|∂_y^j q| / ‖q‖_e**, so |∂^j q| ≤ γ_j(νs)^{−j/2}(1+s)^{−2}(1 + c_e/(1+R₀/2)).
- **Poisson f_c.** ∂_y commutes with the half-plane problem and K_c ≥ 0 with mass 1.
  - x ≤ 2R₀: 2^{(k+1)/2}S^{(k)}, where S^{(k)} := sup|∂_η^k f_c(τ₀)| is the trace.
  - x ≥ 2R₀: coefficient × L_f.
- **Monotonicity:**
  - √z e^zK_p(z) decreases for p > ½ and is constant for p = ½, so wp far for k ≥ 1 is worst at X = R₀.
  - wp near ∝ X^{−1/2}.
  - Poisson far (order 1 + k/2) is worst at x = 2R₀.

| k | wp far (arb) | wp near coeff. (× γ_{k−1}) | Poisson near | Poisson far (× L_f) |
|---|---|---|---|---|
| 0 | 0.72919 | 0.07071 (×1) | 1.41421 S | 0.39899 |
| 1 | 0.44231 | 0.22381 (×γ₀ = 1) | 2 S′ | 0.24205 |
| **2** | **0.72942** | **0.31652** | **2.82843 S″** | **0.39917** |
| **3** | **1.00707** | **0.44762** | **4 S‴** | **0.55110** |

Validation against r8a/f0off (independent derivations): Poisson far 0.39899 vs 0.39900 (k = 0) and 0.24205 vs 0.24211 (k = 1). wp far (k = 1) 0.44231 vs d_far 0.44245. Near (k = 1) 0.22381 vs d_near 0.22568. All agree or are slightly sharper.

**Formula.**
  M_k′ := wp far + near·γ_{k−1}
  F_k := sup|∂_η^k f₀| ≤ M_k′ + max(2^{(k+1)/2}(S^{(k),tr} + M_k′), c_k^P(L_f^tr + 1.82795))
This is 198's convention: zero interior trace ⇒ the f_c trace is −f_wp.

### 2.3 Data rows γ_j (IND, `gamrows.py`, sup over all θ)
| x-range | N192: γ₀ / γ₁ / γ₂ / γ₃ | N384 |
|---|---|---|
| x ≥ 10, r ≤ 40 | 1.00 / 1.25 / 1.59 / 2.76 | 1.00 / 1.28 / 1.76 / 2.79 |
| x ≥ 20, r ≤ 60 | 0.55 / 0.52 / 0.59 / 0.83 | 0.81 / 0.61 / 0.66 / 0.93 |
| x ≥ 40, r ≤ 95 | 0.23 / 0.18 / 0.17 / 0.18 | 0.12 / 0.09 / 0.07 / 0.08 |

- Converged to about 10% on x ≥ 10 (only y-derivatives, spectral in θ). The normaliser ‖q‖_e is itself not converged beyond r ≈ 60 (20 vs 67), as 212 found.
- **Planning: γ₁ = γ₂ = 2** (covers every band).
- The relevant range is x ≥ R₀/2 on the R = 200 orbit: **POD** (same command on `db_orbit_R200_*`, with xmin 100).

**Values (zero trace, γ = 2):** M₂′ = 1.362, M₃′ = 1.902 ⇒ **F₂ = sup|∂²f₀| ≤ 5.216, F₃ = sup|∂³f₀| ≤ 9.512**. At γ = 1: F₂ = 4.02, F₃ = 7.54. With real traces, add 2.83 S^{(2),tr} and 4 S^{(3),tr}; these trace rows are interior-certificate outputs, **POD**.

### 2.4 C_q and the quadratic D_L term
The k₁-part of e^{−τ/2}(M[f₀]k₁ + M[k₁]f₀) is Q = −2f₀k + f₀k_τ + k f₀_τ − k′b, with b := ∫₀^η f₀_τ. The term f₀′∫k_τ goes to f₂ (A_ROUND4 l.1762).

Operator identities used:
- L(ah) = aLh + 2a′h′ + âh, with â := a″ + (η/2)a′.
- Lk′ = (Lk)′ − ½k′.
- ‖(Lk)′‖² = ⟨Λ Lk, Lk⟩ + ½‖Lk‖² ≤ ‖L²k‖‖Lk‖ + ½‖Lk‖².

Π-class conversions (even, n ≥ 2, exact on φ_n):
- ‖k‖ ≤ ‖Lk‖
- ‖k′‖ ≤ √1.5‖Lk‖
- ‖k″‖ ≤ √3‖Lk‖
- the same for k_τ (k_τ ∈ H_Π)

Bound:

  D_L^quad ≤ R₀^{−1/2}[α₁‖Lk‖_J + α₂‖Lk_τ‖_J + B₀(‖L²k‖_J‖Lk‖_J + ½‖Lk‖²_J)^{1/2}]
  α₁ = 2F₀ + 4√1.5F₁ + 2Â₀ + F₀τ + 2√1.5F₁τ + Â_τ + 2√3F₀τ + √1.5B̂ + ½√1.5B₀
  α₂ = F₀ + 2√1.5F₁ + Â₀
  ‖Lk_τ‖_J ≤ m3 + D_h,   ‖L²k‖_J ≤ ‖Lk_τ‖_J + D_L   (so the bound is implicit in D_L and is solved as a fixed point)

Sup rows needed, and their status:

| row | meaning | value used | status |
|---|---|---|---|
| F₀, F₁ | sup\|f₀\|, sup\|f₀′\| | 1.931, 2.007 | 198 (arb, zero trace) |
| F₂ (in Â₀ = F₂ + E₁/2) | sup\|f₀″\| | 5.216 | §2.2 (arb given γ₁) |
| F₃ | sup\|f₀‴\| | 9.512 | §2.2. Enters only through Â_τ's ∂ of f₀_τ; listed for completeness |
| E₁ | sup\|ηf₀′\| | 1.72·F₁ | **planning** (Gaussian shape ratio sup\|ηG′\|/sup\|G′\| = 1.716) |
| F₀τ = C_τ | sup\|f₀_τ\| | 1.931(1+δ_p) + 0.02 = 6.80 at δ_p 2.51 | REDUCED to δ_p (212) |
| F₁τ, F₂τ, E₀τ, E₁τ | τ-derivatives of the sups | (C_τ/F₀)·(F₁, F₂), 1.72× | **planning** scaling |
| B₀ | sup\|∫₀^η f₀_τ\| ≤ ½‖f₀_τ‖_{L¹} | ½(1+δ_p)·2L_f = 6.42 | **planning** |

**C_q := (α₁, α₂, B₀) = (119.4, 13.8, 6.42)** at γ = 2, δ_p = 2.51 (planning); at γ = 1, δ_p = 0: (50.3, 12.6, 3.66).

- α₁ is dominated by the τ-derivative sups (Â_τ 24.4, 2√3C_τ 23.5, 2√1.5 F₁τ 17.3). So **C_q is driven by δ_p**, like B and C_τ.
- Size at D_τ = D̂: D_L^quad = **84 D̂**, against 218's shape-only 3.5. The previous "c·LkJ" planning omitted the L-derivatives of the products and the ‖Lk_τ‖ row.
- Status **REDUCED**:
  - arb pieces: F₂, F₃ kernels, the conversions and the identities;
  - planning pieces: the τ-sups (need x∂ₓ/y∂_y Oseen kernel constants, the same subordination with ∂_t, not done) and E₁;
  - data/trace rows: POD.

**Unit caveat (OPEN, potentially decisive).** Like 212's c and 218's 3.5, these sups are per unit data norm ‖q‖_e = 1 (f₀off normalisation). D_L^quad is **bilinear**: f₀ ∝ ‖q‖_e and k₁ ∝ D̂ ∝ ‖q‖_e. So in D̂-units the row scales with the true ‖q‖_e. The IND ‖q‖_e on R = 100 is 9 (r ≤ 40) and grows with r (212 §1.2). If the true normalisation is ‖q‖_e ≫ 1, the quadratic row as written makes the Neumann defect fail at every t. Which normalisation the assembly uses for x̄'s f₀ must be settled before any D_L number is trusted.

## 3. f-class C_LT = ‖L T₀ L⁻¹‖ on H_Π (even, n ≥ 2). Status: **CLOSED (arb)**

- `re65/agrp_CL.py` **is** the f-class operator: T₀ = Gh − G′∫₀^η h on the even class, Λ = −L with eigenvalue n/2, flux-free = n ≥ 2. It uses the exact identity LT₀ = T₀L − T₀/2 + 2B, the refined block bound, and a tail ‖EQ‖. So 218's "MISSING" was a bookkeeping gap: no new code was needed. cLT.py (IND) is its Galerkin shadow.

| NN (modes 0..NN−2 even) | ‖M‖ | ‖EQ‖ | **C_LT (arb upper)** | Galerkin lower (float) | time |
|---|---|---|---|---|---|
| 24 | 1.40983 | 0.40132 | 1.81115 | 0.759 | 2 s |
| 80 | 1.35440 | 0.18105 | 1.53545 | 0.914 | 18 s |
| **160** | **1.33028** | **0.11849** | **1.44877** | 0.955 | 112 s |

- **C_LT = 1.44877 (arb, NN 160).** It is above the φ-proxy 1.3463 (so the proxy was not a bound; the correction is +7.6%).
- IND cLT.py 0.81 → 0.91 is consistent with the lower values 0.914/0.955.
- Tightening: NN 240/320 is **POD** (`PPL_NU=0.03076923076923077 PPL_D=1.3635 python3 agrp_CL.py 320`, ~15 min single core). Expect ≈ 1.40–1.42, since ‖EQ‖ ∝ NN^{−1/2} and ‖M‖ is still falling.
- Effect: λ_ε = ε₀[C_LT(m3 + D_h) + c_G·LkJ] = **5.768 + 2.752 t** (was 5.4185 + 2.5578 t).

## 4. Final D_L, ε_ell, Neumann defect (`eell227.py`; t = D_τ/D̂; D_L^data = 2.5 D̂ (218 IND); C_LT 1.44877; quad from §2.4, units ‖q‖_e = 1)

  D_L = D_L^data + D_L^ε + D_L^quad,   ε_ell = 9.0956e-3 D_τ + 1.6401e-2 D + 1.4165e-3 D_L + 1.5385e-4 T_x

| t | case | λ_ε | D_L^quad | **λ = D_L/D̂** | T_x | **ε_ell/D̂** | **Neumann ε_ell Γ_win** |
|---|---|---|---|---|---|---|---|
| 1 | γ 2, δ_p 2.51 | 8.52 | 84.1 | **95.1** | 2.34 | **0.161** | **0.295** |
| 2 | same | 11.27 | 97.2 | 110.9 | 2.73 | 0.192 | 0.353 |
| 8.5 | same (IND r 10–20) | 29.16 | 180.5 | 212.2 | 4.52 | 0.395 | 0.725 |
| 31.1 | same (IND r 20–40) | 91.37 | 462.9 | 556.7 | 8.10 | 1.089 | **2.00 (FAILS)** |
| 35.2 | same (IND r 40–60) | 102.65 | 513.6 | 618.7 | 8.59 | 1.214 | 2.23 (FAILS) |
| 1 | γ 1 | 8.52 | 78.7 | 89.7 | 2.34 | 0.153 | 0.281 |
| 31.1 | γ 1, δ_p 0 (optimistic) | 91.37 | 383.4 | 477.3 | 8.10 | 0.977 | 1.79 (FAILS) |
| 31.1 | quad dropped (C_q = 0) | 91.37 | 0 | 93.9 | 8.10 | 0.434 | 0.796 |

- **Neumann defect < 1 iff t < 13.3** (γ 2, δ_p 2.51); t < 16.0 in the optimistic case. 218 had t < 40.2 without the quadratic row.
- At the IND t ≈ 31–35 (r ≤ 60, R = 100, not converged) the defect is **≈ 2: the Neumann step fails.**
  - The failure is carried by D_L^quad (the difference between rows 4 and 8).
  - Within D_L^quad it comes from α₂‖Lk_τ‖ and the B₀ term, both of which grow with t through m3 + D_h.
- C_LT's update alone moves the t = 31.1, C_q = 0 defect from 0.787 (218) to 0.796.
- Levers, none executed:
  - (i) treat the M[f₀]k₁ coefficient terms inside the k₁ operator (A_ROUND4 l.1807 already does this for the barrier), i.e. apply E_ell to the variable-coefficient problem, so they leave S̃. This needs a Γ_win for the perturbed operator;
  - (ii) sharpen the τ-sups (rigorous x∂ₓ kernel constants; the planning scaling ∝ (1+δ_p) may be pessimistic);
  - (iii) larger R₀ (D_L^quad ∝ R₀^{−1/2}, the rest of ε_ell ∝ ν/R₀);
  - (iv) settle the ‖q‖_e unit (§2.4 caveat) first, since it can move the quad row by 10×.

## Summary
| item | status | key numbers |
|---|---|---|
| 1 f_σ column | definition CLOSED; constants CLOSED (arb); sups REDUCED; linear Z-effect = φ-leak already in a; quadratic REDUCED; off-sector W OPEN | u_σ = ∫σΦ, σ = F′ − νF″, F = 2√(πν)μ; mass exact up to a constant c_σ → Q. k = 0.80714, ‖T₀G‖ 2.8277, ‖G²‖ 1.4306. \|μ\|_∞ ≤ 0.936 D ⇒ sup f_σ ≤ 0.352‖q‖_e (18% of sup f₀). Leak in a: 0.0560 |
| 2 sup\|∂²f₀\|, sup\|∂³f₀\| | kernels CLOSED (arb, subordination lemma; reproduces r8a k = 0, 1); F₂, F₃ REDUCED to γ₁, γ₂ (IND ≤ 1.8, POD at R = 200) + trace rows (POD) | wp far 0.7294 / 1.0071; near 0.3165γ₁ / 0.4476γ₂; Poisson 2.83S″ ∨ 0.3992L_f, 4S‴ ∨ 0.5511L_f. Zero trace, γ 2: **F₂ ≤ 5.216, F₃ ≤ 9.512** |
| 2 C_q, D_L^quad | REDUCED (τ-sups, E₁, B₀ planning); unit caveat OPEN | C_q = (α₁, α₂, B₀) = (119.4, 13.8, 6.42); D_L^quad ≈ 84 D̂ at t = 1 (218's 3.5 was far too small) |
| 3 C_LT f-class | CLOSED (arb) | **1.44877** (NN 160; 1.53545 at NN 80); lower 0.955. The proxy 1.3463 was not a bound |
| 4 D_L, ε_ell, Neumann | REDUCED (planning rows) | λ ≈ 95 at t = 1; ε_ell 0.161 D̂, defect 0.295. Neumann < 1 iff t < 13.3. At the IND t ≈ 31 the defect is ≈ 2.0: **fails**. Without the quad row: 0.796 |

## Referee 227/228 (hostile; 227 part)
Reruns (OMP 1, PPL_NU=2/65, PPL_D=1.3635): kern227, fsig227, eell227 reproduce every table entry; CL160.txt arb C_L ≤ 1.448766. Independent mpmath: wp far k=0 0.729191, k=2 0.729416; ‖T₀G‖_H 2.827732; ‖G²‖_H = (4π/3)^{1/4} = 1.43061 ⇒ k = 1.43061/√π = 0.80714 (μ = ε∫Gf/√π). All CONFIRMED.
| item | verdict |
|---|---|
| f_σ definition / mass | ACCEPTED. Slice-flux ODE argument correct; c_σ constant → Q fine. Off-sector W OPEN as stated. |
| linear Z-effect = φ-leak | ACCEPTED_WITH_NOTES: structural identification only (doc says so); 0.056 vs f-unit 0.11–0.27 are different norms, "consistent" is not a check. |
| subordination lemma, kernels | CONFIRMED; r8a Poisson 0.39899/0.24205 and d_far 0.44231 reproduced (d_near 0.22381 < r8a 0.22568, sharper, not an error). |
| F₂ 5.216, F₃ 9.512 | CONFIRMED given γ = 2 (IND, R=100 stand-in), zero trace. |
| C_q (119.4, 13.8, 6.42) | REDUCED; α₁ ~60% planning rows (Â_τ, C_τ, F₁τ scaling ∝ 1+δ_p, E₁ Gaussian ratio). Not a bound. |
| C_LT 1.44877 | CONFIRMED same operator/class: agrp_CL bounds ‖ΛT₀Λ⁻¹‖, Λ = −L, even n ≥ 2, H norm, T₀ = Gh − G′∫h (sup\|G′\| = 1/√(2e) matches). |
| Neumann table | arithmetic CONFIRMED (t < 13.34 / 16.02) — but see normalisation. |
| **normalisation** | **SETTLED AGAINST 227.** 218 l.82: D̂ = 0.37656‖q‖_e ≥ D ⇒ **‖q‖_e ≥ D/0.37656 = 3.62 always**. The f₀ sups are per unit ‖q‖_e, k₁ rows per D̂, so the true quad row is D_L^quad = 84·‖q‖_e·D̂ (t=1). Rescaling (non-quad λ 11.0 fixed): ‖q‖_e = 3.62 ⇒ ε_ell/D̂ ≈ 0.47, defect ≈ 0.87 at t = 1; ‖q‖_e = 9 (IND) ⇒ ≈ 2.0 at **t = 1**. The table's "fails only for t ≥ 13.3" is optimistic by a factor ≥ 3.6 in the quad row: with the rigorous per-‖q‖_e sups the Neumann step fails (or is marginal at the floor ‖q‖_e) at every t. |
| way out | physically f₀ ≈ A G with A = D/√(4πν) = 2.19, i.e. sup\|f₀\| ≈ 1.13·1.931, far below 1.931‖q‖_e ≥ 7. The per-‖q‖_e sup bound is the loss. Needed: a direct certified sup\|∂^j f₀\| in D-units (not via ‖q‖_e), then quad ≈ 84·(1.1–1.5) D̂. OPEN; lever (iv) is mandatory, not optional. |
Verdict 227: numbers CONFIRMED; headline "fails at t ≈ 31, OK for t < 13.3" **REJECTED as stated** — under the only normalisation the chain defines, Neumann fails at essentially all t until f₀ sups are certified in physical units.
