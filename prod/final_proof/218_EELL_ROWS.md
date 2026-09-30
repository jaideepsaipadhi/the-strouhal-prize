# 218. ε_ell: the ∫S̃ routing line by line (bordered system); the rows D_τ, D_L, T_x; final ε_ell and Neumann defect

Parameters as 212: Re 65, ν = 2/65, D = 1.3635, R₀ = 200, ν/R₀ = 1.5385e-4, ε₀ = 0.1550518, A = 2.19276.
Chain inputs (212/199, arb): c_h 1.23463, m3 = 20.769 D + 11.253 D_τ, LkJ (window ‖Lk‖/D) 4.66896, n0 3.71793, C_L̃ 1.3463, Γ_win 1.8364 (IND grid sup).
Scripts (scratchpad `a218/`, float, each < 1 min, OMP_NUM_THREADS=1):
- `qrows.py` (IND curl-data ratios from the orbit dump). Run: `cd final_proof/scripts; SECTOR=0.5 python3 <a218>/qrows.py db_orbit_R100_<grid>.npz rmin rmax`.
- `cG.py` (IND, c_G), `cLT.py` (IND, f-class ‖LT₀L⁻¹‖), `eell218.py` (final table).

Notation. H = L²(e^{η²/4}dη). L = ∂² + (η/2)∂ + ½, with Lφ_n = −(n/2)φ_n and φ_n = ∂ⁿG. D := ∂_τ − (η/2)∂ (= x∂ₓ at fixed y). Mass m(h) := ∫h dη = ⟨h,G⟩_H, ‖G‖²_H = 2√π. Π h := h − (m(h)/2√π)G.
Facts used below (one line each):
- ∫Lh = 0 for decaying h.
- ∫Dh = m′ + m/2.
- Π commutes with ∂_τ, and LΠ = ΠL = L (LG = 0).
- ‖Π‖_H = 1.

## 1. ∫S̃ is absorbed by the Q/flux border. Status: **CLOSED (structure, by hand; not yet refereed)**, with one new free-part column (f_σ) to list

### 1.1 Where E_ell acts
E_ell is the defect between the OU/BL evolution and exact Oseen. Pieces solved by the exact Oseen kernel pay no E_ell (205 (a′)):
- f₀ (data response),
- Q𝔒 (border column),
- f_σ (below).

Only the H-piece pays it. In 200 §4 that piece is the physical, unrepaired Gaussian part f₁ := k₁ + εT̃f, with S̃_raw := f₁,τ − Lf₁.

### 1.2 Mass of every k₁/f₁ forcing term (line by line)
Recall M h = −Gh + T₀h_τ, with T₀h = Gh − G′∫₀^η h and ε′ = −ε/2. Two integrations by parts give ∫T₀h = 2∫Gh (the boundary term vanishes when h ∈ H or h ~ η⁻⁴), so ∫εMh = ε(2∫Gh_τ − ∫Gh).

| forcing term (f₁ / k₁ equation) | ∫ dη | identity | goes to |
|---|---|---|---|
| data χ_b ν^{1/2}x²q (curl data) | ≠ 0 | g = Σ_j[(u_{−j}·∇)u_j − ∇(u_{−j}·u_j)/2] (Lamb form, div u_j = 0) ⇒ ∫g₁dy = ∂ₓ∫(u_{−j,1}u_{j,1} − ½u_{−j}·u_j)dy, an **exact x-derivative** | f₀ (exact Oseen response to g carries it; ∫f₀ is the known data functional, A_ROUND4 l.1082) |
| εLT̃f (repaired k₁ eq.) | **0** | ∫Lh = 0 | — |
| ε(T₀/2 − G)f (repaired k₁ eq., f-form of εZφ) | **0** | ∫T₀f = 2∫Gf | — |
| εMf₁ (unrepaired f₁ eq.) | 2ε∫Gf₁,τ − ε∫Gf₁ | = d/dτ(2ε∫Gf₁) exactly | the mass trajectory μ(τ) (below) |
| εMf₂ (linear, f₂ in polynomial space) | = d/dτ(2ε∫Gf₂) exactly | same line; the boundary term needs f₂ = O(η⁻²), true (weight η^{3+4λ₀}) | μ(τ) |
| e^{−τ/2}M[f₀]k₁, M[k₁]k₁, cross f₂ terms (quadratic) | ≠ 0 | ∫(u u_x + v u_y)dy = ∂ₓ∫u²dy (div-free, decaying), and the pressure part ∂ₓ∫p dy: **exact x-derivatives**, i.e. d/dτ of 𝒩(τ) = c_N e^{−τ/2}∫(quadratic)dη | μ(τ); quadratic, so its size enters Z2 (A_ROUND4 l.2289) |
| E_ell f₁ itself (Π-class f₁) | **0** | ∫E_ell h = (ν/x)(∫D−½)(∫D−3/2)h = (ν/x)(m″ − m′) = 0 when m ≡ 0 | — |

**Conclusion.** ∫S̃_raw = d/dτ 𝓑(τ), with 𝓑 := 2ε∫G(f₁ + f₂) + 𝒩 an explicit functional.

The conserved quantity is 𝓜 := ∫(1 − 2εG)f − 𝒩 − (data flux) (the Q(R) momentum identity). Relative to 205/212 the corrections are:
- It is **not** ∫f. So Q(x) − Q(R₀) = O(2ε₀|∫Gf|) (A_ROUND4 l.2328).
- The φ₁ leak constant leakc = 1.44721 is exactly the linear part of 𝓑 in φ-units: |⟨φ,φ̂₁⟩| ≤ ε·1.447‖φ‖ (agrp_phi l.234). It is already inside the r8c/Γ₁ chain (l̃ = leakc·lT1/(1−ε₀T̄)).

### 1.3 The bordered system (explicit)
Decompose f = f₀[τ̄; g] + Q·𝔒 + f_σ + f₂ + Πf₁. The pieces:
- 𝔒 is the exact-Oseen unit-flux wake (similarity limit G/2√π).
- f_σ is the exact-Oseen field of the mass-transfer source with prescribed mass trajectory 2√π μ(τ) = 𝓑(τ) − 𝓑(τ₀). Its similarity limit is μG, and it is a free-part object measured in sups like f₀.

Unknowns: (Πf₁ ∈ H_Π := even ∩ {m = 0}, Q ∈ ℝ).

  (E)  (Πf₁)_τ − L(Πf₁) = ΠS̃_raw + E_ell(Πf₁),  with Πf₁(τ₀) = 0   [f₁(τ₀) = 0: A_ROUND4 ref 6 / 8a, k(τ₀) = −ε₀T̃φ(τ₀)]
  (B)  l(f) := ∫(1 − 2ε₀G)f(τ₀) − 𝒩(τ₀) − ∫f₀(τ₀) = Q   (A1 row [l, 1]; 𝔒 has unit flux)
  (M)  μ(τ) = (𝓑(τ) − 𝓑(τ₀))/2√π   (algebraic: no unknown and no equation in H)

Consistency check:
- Apply m(·) to (E). The left side gives m′ − 0 = 0.
- The right side gives m(ΠS̃_raw) + m(E_ell Πf₁) = 0 + 0 (last table row).
- So (E) preserves H_Π, and the G-component of every forcing term has left (E) through Π into (M) and the constant into (B).

The E_ell identity (200 §4 / 205) applied to the H_Π unknown reads
  E_ell(Πf₁) = (ν/x)[(D − 3/2)S̃ + ∂²S̃ + ∂⁴(Πf₁)],  with **S̃ := ΠS̃_raw**,
and every term on the right has zero mass (∫(D−3/2)S̃ = m′ − m = 0). Hence:
- ∂²S̃ = ∂²L⁻¹(LS̃), where L⁻¹ is well defined on H_Π and c₂ = √3.
- ∂⁴Πf₁ = ∂⁴L⁻²(L²Πf₁), with c₄ = √360/4.
- The rows may be taken on the raw forcing: ‖ΠS̃_raw‖ ≤ ‖S̃_raw‖, ‖(ΠS̃)_τ‖ = ‖ΠS̃_raw,τ‖ ≤ ‖S̃_raw,τ‖, ‖LΠS̃‖ = ‖LS̃_raw‖.
- **So 212's ε_ell formula holds verbatim on the projected remainder.** The routing costs nothing in ε_ell.

### 1.4 Cost of the routing, and a robustness bound
- **New free-part column f_σ.** |μ| ≤ ε·k‖f‖_H with k = 2‖e^{−η²/2}‖_H/2√π = 0.8071. It enters:
  - k₁ via εMf_σ (Gaussian-localised, O(ε₀²));
  - Z2 via its quadratic part.
  f_σ must be added to the free-part list (sup|f_σ|, sup|∂f_σ| ≤ |μ|·sup|G|, |G′|, plus the O(ν/x) Oseen correction). **OPEN (bookkeeping only).**
- **If the routing were not accepted** (the G-component kept in the H unknown), E_ell(μG) = (ν/x)[μ″G + 2μ′G″ − μ′G + μG⁗] (by hand, from DG = G/2 + G″). The extra cost is
  (ν/R₀)[‖G⁗‖|μ| + (2‖G″‖ + ‖G‖)|μ′| + ‖G‖|μ″|], where ‖G⁗‖ = 2.3059, ‖G″‖ = 1.3313, ‖G‖ = 1.8828.
  - With n0, m3 and a Re-50 m2 ≈ 11 (planning) this is **≈ 2.9e-3 D**, i.e. 11% of ε_ell at D_τ = D.
  - So the routing is not load-bearing for the Neumann step. It removes a 2.9e-3 D term, nothing more.

## 2. The rows. Status: D_τ **REDUCED** to one sup ratio (IND, not converged); D_L **REDUCED** to existing rows plus one IND ratio (converged) plus one formula-level quadratic constant; T_x **CLOSED as a reduction** to D, D_τ

Common conversion (A_ROUND4 8a, D1): S_data = χ_b ν^{1/2}x²q, χ_b = e^{−bη²/4} (b = 1), x²e ≤ 1 on x ≥ R₀. This gives
  ‖S_data‖_J ≤ (2√πν)^{1/2}‖q‖_e =: **D̂ = 0.37656‖q‖_e** (≥ D).
All ratios below are per D̂. Every other ε_ell term is linear in D ≤ D̂, so D̂-units are an upper bound.

### 2.1 D_τ (the τ-derivative of the curl data)
| item | value |
|---|---|
| definition | D_τ := sup_j ‖∂_τ S_data‖_{L²(J_j;H)}, with ∂_τ at fixed η, on unit windows J_j ⊂ [τ₀, ∞) |
| identity | ∂_τ|_η = D_p = x∂ₓ + (y/2)∂_y (round 13), and D_p(x²) = 2x² ⇒ ∂_τ S_data = χ_b ν^{1/2}x²(D_p + 2)q (χ_b depends on η only, so it commutes) |
| bound | **D_τ ≤ D̂ · δ_τ^q**, where δ_τ^q := ‖(D_p + 2)q‖_e/‖q‖_e, weight e = 1/min(W⁴, Ŵ⁵V²) (Round-8a) |
| ε-part | not in D_τ: it is c_h D in D_h = D_τ + c_h D (212 §2.2) |
| supplier | the certificate's k ≠ 0 exterior extension: q = curl Σ_j ω_{−j}u_j^⊥, sup over r ≥ R₀ out to x ~ 1/κ (same flag as δ_p, 212 §1.2). **POD** on R = 200 with spectral velocity |
| relation to δ_p | not implied by it. curl and D_p do not commute: D_p q = ∂ₓ(D_p − 1)g₂ − ∂_y(D_p − ½)g₁, so δ_τ^q needs one more derivative of the same product |

IND (`qrows.py`, sector |θ| ≤ 0.5):

| r-band | N192: ‖q‖_e / δ_τ^q | N384: ‖q‖_e / δ_τ^q |
|---|---|---|
| [10,20] | 8.85 / 7.83 | 9.00 / 8.53 |
| [20,40] | 4.89 / 23.5 | 5.42 / 31.1 |
| [40,60] | 4.59 / 26.5 | 7.25 / 35.2 |

- Not grid-converged: 25–35% moves between grids, the same quadrature-remainder mechanism as δ_p.
- The size 8–35 is **far above** the D_τ = D convention of 205/212.
- The floor is 2 (the x² factor), and it can only be undercut by cancellation with D_p q.

### 2.2 D_L (L applied to the k₁ forcing)
Definition: D_L := sup_j ‖LS̃‖_{L²(J_j;H)} = D_L^data + D_L^ε + D_L^quad.

**Data part.** η∂_η = y∂_y and ∂_η² = νx∂_y² give
  L S_data = χ_b ν^{1/2}x²[νx∂_y² + ½y∂_y + ½]q + (χ_b-commutator: χ_b″, ηχ_b′ terms, Gaussian, ≤ same ratios × O(1)).
Hence **D_L^data ≤ D̂·δ_L^q**, δ_L^q := ‖(νx∂_y² + ½y∂_y + ½)q‖_e/‖q‖_e.

IND (`qrows.py`, N192 / N384):

| r-band | δ_L^q (N192 / N384) | y∂_y ratio | νx∂_y² ratio |
|---|---|---|---|
| [10,20] | 2.50 / 2.48 | 5.0 / 5.4 | 1.59 / 1.76 |
| [20,40] | 1.99 / 2.07 | 5.1 / 4.8 | 1.07 / 1.10 |
| [40,60] | 0.67 / 0.59 | 2.1 / 2.0 | 0.73 / 0.61 |

- **Converged to ≈ 4%.** Only η-derivatives are involved, which are resolved spectrally in θ, so there is no x-phase problem.
- Planning value: **δ_L^q = 2.5**.
- (The χ_b-commutator is not separately measured; it is Gaussian and O(1).)

**ε part (bounded by existing rows).** In the f₁ equation, S̃_ε = εMf = ε(T₀f_τ − Gf), so
  L S̃_ε = ε[(LT₀L⁻¹)Lf_τ − (L G L⁻¹)Lf].
Also Lf_τ = f_ττ − S̃_τ, so ‖Lf_τ‖_J ≤ m3 + D_h. Hence
  **D_L^ε ≤ ε₀[C_LT(m3 + D_τ + c_h D) + c_G·LkJ·D] = 5.4185 D + 2.5578 D_τ.**
Constants:
- c_G := ‖L(G·)L⁻¹‖ on H_Π = **1.137 (IND**, `cG.py`: 1.1310 / 1.1363 / 1.1376 at 160/240/320 modes); 1.14 used.
- C_LT := ‖LT₀L⁻¹‖ on H_Π in the f-class. IND `cLT.py` gives 0.809 / 0.874 / 0.906 at 120/200/280 modes, **not converged** (still growing).
  - Planning uses the φ-class arb value C_L̃ = 1.3463. The two classes are not isometric (‖φ_n‖/‖φ_{n−1}‖ = √(n/2)), so this is a proxy, not a bound.
  - The f-class arb constant is **MISSING**. It is the same agrp_phi machinery with the basis shifted by one.

**Quadratic part (formula level only).**
- D_L^quad = ‖L(e^{−τ/2}M[f₀]k₁ + …)‖_J ≤ R₀^{−1/2}·C_q·(level-1/level-2 k₁ norms).
- C_q needs sup|∂²f₀| and sup|∂³f₀| (same Poisson/Oseen constants as sup f₀; not computed). **MISSING.**
- Planning: c·LkJ = 0.759 × 4.669 = **3.5 D̂** (c = M[f₀]k₁ coefficient at δ_p = 2.51, 212 §1.4). This is shape only, not a bound; the table below also shows 20.

**Total.** λ := D_L/D̂ ≈ 2.5 + 3.5 + 5.42 + 2.56·(D_τ/D̂).
- **At D_τ = D this is 14.0, not the λ ≈ 1 implicit in 205/212's headline 0.0255.**
- λ grows with D_τ through the m3/D_h dependence.

### 2.3 T_x (interface term)
| item | value |
|---|---|
| definition | T_x := ‖R₀∂ₓf₁(R₀,·)‖_H, first window (referee 5(f)). The free part's ∂ₓ trace belongs to f₀ and E_int (9.6e-3 t_wx + 1.95e-3 t_ux), not here |
| identity | x∂ₓ\|_y = D, and f₁(τ₀) = 0 (so ∂f₁(τ₀) = Lf₁(τ₀) = 0) ⇒ R₀∂ₓf₁(R₀) = ∂_τf₁(τ₀) = S̃_raw(τ₀) |
| bound | 1-D trace on a unit window: \|h(τ₀)\|² ≤ ‖h‖²_J + 2‖h‖_J‖h_τ‖_J ⇒ **T_x ≤ (D² + 2D·D_h)^{1/2} = D̂(1 + 2(t + c_h))^{1/2}**, t := D_τ/D̂ |
| value | 2.339 D̂ at t = 1, giving (ν/R₀)T_x = 3.6e-4 D̂. **No new row.** |
| supplier | none beyond D, D_τ. Conditional on f₁(τ₀) = 0 (A_ROUND4 ref 6; referee-accepted) |

## 3. Final ε_ell and Neumann defect (`eell218.py`; coefficients arb, row values IND/planning)
  ε_ell ≤ (ν/R₀)[(1+c₄)(D_τ + c_h D) + (1+2c₂+c₄)D_L + D + c₄(αD + βD_τ) + T_x]
    = 9.0956e-3 D_τ + 1.6401e-2 D + 1.4165e-3 D_L + 1.5385e-4 T_x
    ≈ **(0.0326 + 0.01272 t) D̂** + T_x term (with δ_L^q = 2.5, quad 3.5, C_LT 1.3463, c_G 1.14).

| t = D_τ/D̂ | source of t | λ = D_L/D̂ | T_x/D̂ | **ε_ell/D̂** | **Neumann ε_ell·Γ_win** |
|---|---|---|---|---|---|
| 1 | 205/212 convention (unsupported) | 13.98 | 2.34 | 0.0457 | 0.084 |
| 2 | x²-floor | 16.53 | 2.73 | 0.0584 | 0.107 |
| 8.5 | IND r ∈ [10,20] (N384) | 33.2 | 4.52 | 0.141 | 0.260 |
| **31.1** | **IND r ∈ [20,40] (N384)** | 91.0 | 8.10 | **0.429** | **0.789** |
| 35.2 | IND r ∈ [40,60] (N384) | 101.5 | 8.60 | 0.482 | 0.884 |
| 31.1, quad 20 | pessimistic C_q | 107.5 | 8.10 | 0.453 | 0.831 |
| 50 | — | 139.3 | 10.17 | 0.670 | **1.23 (fails)** |

- **Neumann defect < 1 iff t = D_τ/D̂ < 40.2.** This replaces 212's D_τ/D < 58: the λ-coupling through m3 and D_h was missing there.
- At IND r ≤ 60 values the defect is 0.79–0.88. That passes, but with a margin of only 12–21%, and the relevant values (r ∈ [R₀/2, R₀] and beyond, on R = 200) are unmeasured.
- The 205/212 headline 0.0255 D / 0.047 was built on D_τ = D and D_L ≈ 0. **Both conventions are withdrawn.**
  - The honest planning value at the converged-looking r ≤ 20 band is 0.14 D̂ / 0.26.
  - At the r ∈ [20,60] band it is 0.43–0.48 D̂ / 0.79–0.88.
- ε_ell feeds only the Neumann step for the k₁ problem, i.e. b0_A through 1/(1 − defect). At defect 0.79 that inflation is ×4.7, against ×1.05 at 0.047. **This is the practical cost**, and it propagates to b0 in the Y/Z2 radii (212 §3.2 was already marginal).

## Summary
| item | status | key numbers |
|---|---|---|
| 1 ∫S̃ routing | **CLOSED (structure, by hand)**; f_σ bookkeeping OPEN | Every k₁/f₁ forcing term is either mass-free (εLT̃f, ε(T₀/2−G)f, E_ell on H_Π) or has mass equal to an exact τ-derivative (εMf₁, εMf₂ → d/dτ(2ε∫Gf); quadratic → BL/NS momentum flux; data → Lamb-form ∂ₓ flux, carried by f₀). Bordered system (E)/(B)/(M): H_Π unknown plus Q, with the mass trajectory in the exact-Oseen column f_σ. 212's formula holds verbatim on ΠS̃. Not load-bearing: keeping the mass in H would cost ≈ 2.9e-3 D (planning) |
| 2 D_τ | REDUCED; **POD** | D_τ ≤ D̂·‖(D_p+2)q‖_e/‖q‖_e, D̂ = 0.37656‖q‖_e. IND ratio 7.8–8.5 (r 10–20), 23–31 (20–40), 26–35 (40–60): not converged, and ≫ 1 |
| 2 D_L | REDUCED | = data (IND δ_L^q ≈ 2.5, converged ±4%) + ε-part 5.42 D + 2.56 D_τ (via m3, D_h, LkJ; c_G 1.137 IND; C_LT f-class arb MISSING, proxy 1.3463) + quadratic (C_q needs sup\|∂²f₀\|, \|∂³f₀\|: MISSING; planning 3.5). λ ≈ 14 at D_τ = D |
| 2 T_x | CLOSED (reduction) | T_x = ‖S̃(τ₀)‖ ≤ (D² + 2D·D_h)^{1/2}; 2.34 D̂ at D_τ = D. No new row |
| 3 ε_ell, Neumann | REDUCED (planning) | ε_ell ≈ (0.0326 + 0.0127 t)D̂. Neumann < 1 iff t < 40.2 (not 58). At the IND t = 31–35 the defect is 0.79–0.88; at t = 8.5 it is 0.26. 0.0255/0.047 withdrawn (it assumed D_τ = D, D_L ≈ 0) |

## Referee 218/219/220/221 (item 218)
- 1.2 mass identities: ∫T₀h = 2∫Gh (one IBP, boundary G·∫₀^η h → 0) CHECKED; d/dτ(2ε∫Gf) = 2ε∫Gf_τ − ε∫Gf with ε′ = −ε/2 CHECKED; ∫Dh = m′ + m/2 CHECKED; Π is the H-orthogonal projector onto G^⊥ (m(h) = ⟨h,G⟩_H, ‖G‖²_H = 2√π) so ‖Π‖ = 1, LΠ = ΠL = L CHECKED. Data/quadratic rows "exact x-derivative" are by hand and ACCEPTED at structure level; the f₀-carries-data-mass claim relies on A_ROUND4 l.1082, not re-verified. f_σ column OPEN as stated. Verdict: **ACCEPTED (structure), not load-bearing** (2.9e-3 D alternative is planning-grade).
- 2.1 D_τ: ∂_τ|_η = x∂ₓ + (y/2)∂_y and (D_p+2) from x² CHECKED. "Floor 2" is NOT a floor (cancellation possible, as the doc itself admits); read it as a scale. Ratios unconverged (25–35% grid drift). **REDUCED / POD, correctly labelled.**
- 2.2 D_L: C_LT f-class uses the φ-class arb value as a proxy while the IND f-class value is still rising (0.81→0.91); C_q MISSING. Both are genuine gaps: λ is planning only. **REDUCED.**
- 2.3 T_x: trace inequality |h(τ₀)|² ≤ ‖h‖² + 2‖h‖‖h_τ‖ correct; **ACCEPTED (reduction)**, conditional on f₁(τ₀) = 0.
- 3: coefficients re-derived: (1+c₄)ν/R₀ = 8.84e-4, +c₄·11.253·ν/R₀ → 9.096e-3; (1+2c₂+c₄)ν/R₀ = 1.4165e-3; t-slope 0.01272, constant 0.0326 CHECKED; t = 31.1 → 0.428 D̂, ×1.8364 = 0.787, 1/(1−0.787) = 4.7 CHECKED. Threshold t < 40.2 ignores T_x (≈0.1 in t); fine. The "b0_A ×4.7" consequence assumes the Neumann inflation multiplies b0_A wholesale — asserted, not traced through agrp_r8c `b0A`; **PLAUSIBLE, needs the assembly rerun**. Overall: the withdrawal of 0.0255/0.047 is correct and important; current defect 0.79–0.88 rests on unconverged IND ratios at r ≤ 60 only. **REDUCED (planning); POD for R = 200 rows.**
