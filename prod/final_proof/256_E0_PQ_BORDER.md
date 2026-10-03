# 256. Group A: the E₀ = sup|ηf₀| row; the decay lemma for ∫p_q dy (and c₀ ≡ ℓ₀(residual)); the c₀ / c_r border rows in the Q/A1 system

Parameters as 234/246/247: Re 65, ν = 2/65, a = 1/(2ν) = 16.25, R₀ = 200, e₀ = R₀^{−½} = 0.0707107, S = √(πν) = 0.31091. **D ∈ [1.36, 1.47]** (253 interval), A = D/√(4πν) = 1.608196·D ∈ [2.18714, 2.36404]; ε₀ = A·e₀ ∝ D (0.1550518 at D = 1.3635). C² smootherstep cut convention (no effect on anything below).
Trigger: Referee 247/248 open items: E₀ row (248 §3, planning ≤ 20F₀), decay lemma for ∫p_q dy (247 §2.2), c₀ must be removed before slicing (Ref 247 (e)(i)), border rows c₀ and c_r (247 §1.1/§2.2).
Scripts (scratchpad `a256/`, OMP_NUM_THREADS=1, PPL_NU=0.03076923076923077):
- `fD256.py`: mpmath.iv interval sup of the f_D majorant (rigorous), plus float exact sup; 40 s.
- `eta256.py ORBIT R0′ D_eff X…`: η-weighted SR rows, trace rows, stand-in sups (float, **IND**); 4 s.

## 0. Findings before the rows
1. **c₀ is not a free border unknown.** For any exterior field that is divergence-free near the circle, 2πc₀ = ∮ n·𝓡 ds, with 𝓡 the momentum residual of the Newton map (§2.3). So c₀ = 0 at every zero of F, and the log term can be dropped from the map without changing its zeros. **Border entry 0, δs = 0, ΔZ = 0.**
2. **The Riesz slice constant is zero, not just constant.** ∫(T₁₁ + p_q)dy ≡ 0 on every slice x > R₀ (Lemma DL, §2.1). So |∫p_q dy| = |∫T₁₁ dy| ≤ π√2‖v‖²x^{−½} on the X-ball. The rate is x^{−½}, and it is sharp (squared momentum deficit).
3. **Erratum 247 §2.2:** ∂ₓ∫c₀ log r dy "= 2πc₀" should read **πc₀**, since ∫x/(x²+y²)dy = π. The regularised form is required anyway (Ref 247 (e)(i)). Moot after finding 1.
4. **E₀ is far below the 248 demand (≤ 20F₀).** Rigorous f_D part ≤ 1.3806·D (≤ 2.03). IND total on the stand-in is 2.05–2.32. The rigorous structure with IND inputs gives ≤ 4.9.

## 1. The E₀ row, E₀ := sup_{τ≥τ₀,η}|ηf₀|. Status: f_D part **CLOSED (rigorous)**; remainder lemma **PROVED**; remainder value **IND**; rigorous inputs **REDUCED → POD**

Units: f = √x·u and η = y/√(νx), so **ηf = y·u/√ν** exactly, with no √X factor. Every row below is X-uniform.
Split (234/246): f₀ = f_D(F_tr) + f_r, and f_r = V_q + P[τ′], where V_q = Φ∗(1_E q) and τ′ := τ_r − V_q|_{R₀}. f_D carries the certified trace flux F_tr (246 §4). D − F_tr goes to Q.

### 1.1 f_D part. Status **CLOSED (rigorous, interval arithmetic)**
Lemma. K₀(z) ≤ √(π/2z)e^{−z} for z > 0 (√z e^zK₀(z) increases to √(π/2); 234 §1). With ρ := √(1 + νη²/X) and X(ρ − 1) = νη²/(1 + ρ):

  f_D ≤ A·ρ^{−½}·exp(−η²/(2(1+ρ))),  so  |ηf_D| ≤ A·g(η),  g := η·exp(−η²/(2(1+ρ₀(η)))),  ρ₀ = ρ|_{X=R₀} (worst X).

`fD256.py`:
- mpmath.iv over 40 000 η-cells on [0, 40], with endpoint monotone bounds: sup g ≤ **0.858404**.
- Tail η ≥ 40: g ≤ ηe^{−8.01η} ≤ 3e-138.
- Gaussian limit √2e^{−½} = 0.857764. The exact float sup/A is 0.857698 / 0.857731 / 0.857763 at X = 200 / 400 / 1e4, so the bound is 0.07% loose.

| D | 1.36 | 1.3635 | 1.4557 | 1.47 |
|---|---|---|---|---|
| **E₀_D ≤ 0.858404·A = 1.38048·D** | **1.8775** | 1.8823 | 2.0096 | **2.0293** |

This is 248's planning value 1.9 (≈ 0.86A), now proved and given as a function of D. When f_D is put at amplitude F_tr, replace D by F_tr.

### 1.2 Remainder lemma (η-weighted slice rows). Status **PROVED** (Young per slice + subordination; closed-form kernels)
Use |y| ≤ |y − y′| + |y′| inside both convolutions.

**(SR_η) data part.** For X ≥ R₀:
  √ν·|ηV_q(X, ·)| ≤ ∫_{R₀}^∞ [ min(m₁(t)S₀(s), C₁(t)L₀(s)) + min(m(t)S_y(s), Φ₀(t)L_y(s)) ] ds,  t = X − s,
- S₀ = sup_y|q(s,·)| and L₀ = ∫|q|dy; S_y = sup_y|y q| and L_y = ∫|y q|dy (per slice);
- m(t) and Φ₀(t) are as in 246 §2.1;
- **m₁(t) := ‖|y|Φ(t,·)‖_{L¹} = (2|t|/π)e^{at}K₁(a|t|)** (exact). Proof: ∫|y|p_s dy = π^{−1}e^{−(t−s)²/4νs}, and ∫₀^∞e^{−α/s−βs}ds = 2√(α/β)K₁(2√(αβ)). This gives m₁ ~ 2√(νt/π) as t → ∞, 4ν/π as t → 0⁺, and ~e^{−2a|t|} upstream;
- **C₁(t) := sup_y|y|Φ(t,·) ≤ e^{−½}/√(2π) = 0.241971** for t > 0, and ×e^{−|t|/ν} for t < 0. Proof: sup_y|y|e^{−y²/4νs} = √(2νs)e^{−½}, and ∫s^{−½}e^{−α/s−βs}ds = √(π/β)e^{−2√(αβ)}. The bound is scale-free.

**(P_η) trace part.** K_c ≥ 0 has mass 1, and sup_y|y|K_c(t,·) ≤ **0.241971** (same computation with the (t/s) factor, using ∫s^{−3/2}e^{−α/s−βs} = √(π/α)e^{−2√(αβ)}). Hence, for every X ≥ R₀,
  |ηP[τ′](X, ·)| ≤ sup_η|ητ′| + 0.241971·∫|τ′|dη  (τ′ in η-units at x = R₀; both terms are scale-invariant).

**Row.** E₀ ≤ E₀_D(F_tr) + SR_η/√ν + sup|ητ′| + 0.24197‖τ′‖_{L¹_η}.

### 1.3 IND sizes (`eta256.py`, R = 100 stand-in `db_orbit_R100_*`, harmonic 1, D_eff = 1.24 flux-matched, h 0.25)
| R₀′ | grid | X | TRUE sup\|ηV_q\| | **SR_η** (m₁S₀∧C₁L₀ ; mS_y∧Φ₀L_y) | SR/TRUE |
|---|---|---|---|---|---|
| 40 | N192 | 60 / 80 / 95 | 0.106 / 0.148 / 0.159 | **0.354 / 0.523 / 0.605** (0.159 ; 0.445 at 95) | 3.3–3.8 |
| 40 | N384 | 60 / 95 | 0.128 / 0.196 | 0.513 / 0.991 | 4.0–5.1 |
| 60 | N192 | 80 / 95 | 0.063 / 0.087 | 0.129 / 0.189 | 2.0–2.2 |

| trace x = R₀′ (\|y\| ≤ 25) | sup\|ητ′\| | ∫\|τ′\|dη | **E₀^P bound** |
|---|---|---|---|
| 40 (N192 / N384) | 1.145 / 1.130 | 4.11 / 4.03 | **2.14 / 2.11** (|y| ≤ 40: 2.27) |
| 60 (N192) | 1.054 | 3.15 | **1.82** |

Direct stand-in sups on x = X, |y| ≤ 25 (N192; N384 within 5%):

| X | sup\|ηf\| (full) | sup\|ηf_D(1.24)\| | sup\|η(f − f_D)\| |
|---|---|---|---|
| 60 / 80 / 95 | 2.05 / 2.26 / 2.32 | 1.71 | 1.05 / 1.17 / 1.33 |

Readings:
- The physical E₀ (≈ 2.3) exceeds its f_D part, unlike F₀ (234: sup f < A). ηf sees the virtual-origin widening and the box's lateral lobes. ∫|f|dη = 8.1–8.9 against ∫f = 7.07 on the trace: negative lobes, a box artefact (246 §4).
- **Rigorous structure, IND inputs** (R₀′ 40, X 95, worst of both grids): E₀ ≤ 2.03 (D 1.47) + 0.99 + 2.27 ≈ **5.3**. With the flux-matched 1.71: ≈ 5.0.
- **Against 248's demand E₀ ≤ 20F₀** (F₀ ≥ 2.58 in every 246 scenario, so the demand is ≥ 51.6): margin ≈ ×10 (structure), ×22 (IND). The T_G tail η ≥ 60 then costs nothing (248 §3).
- At 1.14·E₀ the drift term εβ∂_τd is ≤ 6.0, against m₀ ≥ 92.7.

### 1.4 What is missing for a rigorous E₀
| input | route | status |
|---|---|---|
| S₀, L₀, S_y, L_y on s ≥ 200 | same as 246 §2.2. L_y needs one extra y-moment: Cauchy–Schwarz with the Gaussian weight of the 242 H_β energies (∫\|y\|\|ab\| ≤ ‖\|y\|^{½}a‖‖\|y\|^{½}b‖) | **REDUCED → POD** (242 energies IND) |
| τ′ rows at R₀ (sup\|ητ′\|, ‖τ′‖_{L¹}) | interior-certificate trace (the same family as S_r^{(k)}, 227/234) | **POD** |
| F_tr | 246 flux row | POD |

POD:
```
cd final_proof/scripts; OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 RMAX=<R-2> YM=60 \
  python3 <scratch>/a256/eta256.py db_orbit_R200_<grid>.npz <R-60> <F_tr> <R-40> <R-20> <R-5>   # two grids; s≥200 rows from the 242 street march as in 246
```

## 2. Decay lemma for ∫p_q dy, and the c₀ part

Setting: T_ij = time-averaged v_iv_j (mean-deficit square plus Reynolds stresses), multiplied by 1_{r≥R₀}. p_q := R_iR_jT_ij, i.e. −Δp_q = ∂_i∂_jT_ij.
Hypotheses (H):
- (H1) T ∈ C^{0,α} on each slab |x − x₀| < δ ⊂ {x > R₀};
- (H2) |T(x,y)| ≤ Θ(x)(1+|y|)^{−2};
- (H3) ℓ(x′) := Σ_ij∫|T_ij(x′,y)|dy satisfies ∫ℓ(x′)(1+|x₀−x′|)^{−1}dx′ < ∞ (over all x′ ∈ ℝ, including upstream and lateral slices).

### 2.1 Lemma DL. Status **PROVED (by hand, not yet refereed)**
For every x₀ > R₀:  **∫p_q(x₀,y)dy = −∫T₁₁(x₀,y)dy.**  Hence ∫(T₁₁ + p_q)dy ≡ 0 (247's polynomial P is 0), and |∫p_q dy| ≤ ∫|T₁₁|dy.

Proof.
- p_q = −½trT − (1/2π) p.v.∫K_ij(z − z′)T_ij(z′)dz′, with K_ij = (δ_ij|z|² − 2z_iz_j)/|z|⁴.
- **Slice integrals of the kernel vanish.** For t ≠ 0, ∫K₁₁(t,y)dy = π/|t| − 2t²·π/(2|t|³) = 0. K₂₂ = −K₁₁, and K₁₂ is odd in y.
- **Slice L¹ norm.** ∫|K_ij(t,·)|dy = 2/|t| (∫|s²−1|/(1+s²)²ds = 2, ∫2|s|/(1+s²)²ds = 2).
- Split T = T_n + T_f with T_n := T·1_{|x′−x₀|<δ}.
- (a) Far part. The distance is ≥ δ, so there is no δ-term and no p.v. By (H3) and the 2/|t| bound, Fubini holds, and ∫p[T_f](x₀,y)dy = −(1/2π)∫T_f·(∫K dy) = 0.
- (b) Near part. T_n ∈ L¹(ℝ²) by (H2)–(H3), so T̂_n is continuous. By (H1)–(H2), p[T_n](x,·) is in L¹_y locally uniformly (|p| ≲ log|y|/y²).
  - J(x) := ∫(T_{n,11} + p[T_n])dy then has x-Fourier transform T̂₁₁(ξ,0) − (ξ_iξ_j/|ξ|²)|_{ζ=0}T̂_ij(ξ,0) = 0 for ξ ≠ 0. So J is a polynomial.
  - By (a) applied to T_n, J = 0 for |x − x₀| > δ. So J ≡ 0. ∎

**(H) on the group-A class. Status: H2, H3 CLOSED from the X rows; H1 REDUCED.**
- The X-ball gives |v| ≤ ‖v‖/W with W² = (1+r)(1+r−x).
- Since r − x = y²/(r+x) ≥ y²/(2r), W² ≥ x + y²/2 downstream and W² ~ 2r² upstream. So:
  - ℓ(x) ≤ 2‖v‖²·π√2·x^{−½} (x > 0; Σ_ij|v_iv_j| ≤ 2|v|²);
  - ℓ(x) ≲ π/(2|x|) upstream;
  - both are integrable against (1+|x₀−x|)^{−1}.
- H1 follows from the W|ω| and W|∇u| rows (Lipschitz in x). The rows exist, but this is not written line by line.

### 2.2 Explicit rate
Downstream slice bound (exact, from W² ≥ x + y²/2): ∫dy/(x + y²/2) = π√2/√x. Hence:

| quantity | bound | at x = R₀ = 200 | D-dependence |
|---|---|---|---|
| per unit X-ball (Z2 / linearisation use) | \|∫p_q dy\| ≤ **π√2·‖v‖²·x^{−½}** | 0.31416‖v‖² | none |
| full solution, f_D level (leading order, IND) | ∫T₁₁ dy ≈ D²/(2√(2πνx)) = 1.1372D²x^{−½} | 0.1487 (D 1.36) / 0.1737 (D 1.47) | ∝ D² |

- **Answer to the task:** ∫p_q dy − (c₀-part) → 0 as x^{−½}, with constant π√2 per ball² (rigorous under (H)).
- Since P ≡ 0, the exterior quadratic x-momentum flux is identically zero. **μ_quad(exterior) = 0 exactly**, not only "cancels in differences" (247 §2.1).
- ΔZ2_μq(exterior) = 0 now depends only on (H1) and on c₀ (§2.3). 235's fallback 9.0 / 17.1 / 112 can be retired once H1 is written.

### 2.3 Lemma C0: the log-moment is the residual flux. Status **PROVED (by hand)**; border consequence **CLOSED (structure)**
Let 𝓡_i := ∂₁v_i + ∂_jT_ij + ∂_ip − νΔv_i, the time-averaged x-momentum residual of the map at the current point (0 at a solution). Define p_h := p − p_q, harmonic on r > R₀ when 𝓡 = 0, and c₀ := (1/2π)∮_{R}∂_r p_h ds.
- From −Δp_q = ∂_i∂_j(T1_{r≥R₀}), integrate over B_R, R > R₀. The indicator layer at R₀ integrates to 0 under the outer ∂_i, so **∮_R∂_r p_q = −∮_R n_i∂_jT_ij**. This needs T ∈ C¹ near r = R.
- Then 2πc₀ = ∮_R n·𝓡 − ∮_R n·∂₁v + ν∮_R n·Δv, and:
  - ∮n·∂₁v = d/dh ∮n·v(z + he₁)ds = 0, because v is div-free on the annulus, so the flux through every enclosing circle is the same. **Zero net flux is not needed**, so the ramp/source columns (c_r) do not spoil this.
  - ∮n·Δv = −∮∂_sω ds = 0 (div-free).
- **Hence 2πc₀ = ∮_R n·𝓡 ds = ℓ₀(F(x)): a fixed linear functional of the residual.**

Consequence (removal before slicing):
- Define F̃ as F with the exterior slice taken on p − ℓ₀(F(x))·log r, i.e. log removed. The interior block is unchanged.
- **F̃ and F have the same zeros:**
  - F̃ = 0 ⇒ interior and exterior residual 0 ⇒ c₀ = 0 ⇒ F̃ = F;
  - conversely, F = 0 ⇒ c₀ = 0 ⇒ F̃ = F = 0.
- The group-A bounds (247 §2, and §2.1 here) are bounds on F̃. **c₀ therefore needs no border unknown:**

| c₀ row | entry in the Q/A1 bordered matrix | δs | ΔZ1 / ΔZ2 | status |
|---|---|---|---|---|
| value | 0 (c₀ = ℓ₀(F) is eliminated, not bordered) | **0** | **0** | CLOSED (structure), given the convention check below |

Convention check: the interface pressure used by the exterior must be the one whose residual is 𝓡. If the exterior pressure is instead fixed by a Neumann trace from the interior Galerkin pressure, then ℓ₀ picks up the interior momentum residual at r = R₀, which is still zero at solutions. **Doc/code check of the interface convention: OPEN (one line in the glue spec).**

## 3. The c_r border row (Q/A1; 218 (B), A_ROUND4 5.4)

### 3.1 Definition. Status **CLOSED** (algebra)
- The 247 ramp continues the line-source density q = F′ into r < R₀ on [R₀ − ℓ_r, R₀], ℓ_r = R₀/2. It carries the constant flux c_r = q(R₀)ℓ_r/2 = Sμ′(τ₀)/2 (u-units).
- Like c_σ (227), it is absorbed by Q. The border row (B) becomes
  l̃(f) := l(f) + λ_r(f) = Q,  λ_r := ν^{−½}c_r = (√π/2)·μ′(τ₀)  (η-flux units; ν^{−½}S/2 = √π/2 = 0.886227).
- **By §2, μ_quad(exterior) = 0**, so μ′ = μ′_lin and **λ_r is linear**: no Z2 entry. Its exterior field is already inside Q̄ (247 §1.2), so there is no new Z2_par term.

### 3.2 Size per unit X-ball (m′ ≤ c₁(2t+1), c₁ = ε₀J_a/2√π = 0.15281·D/1.3635 = 0.112072·D)
|λ_r| ≤ 0.886227·c₁(2t+1) = **0.099322·D·(2t+1)** per ‖v‖;  c_r ≤ S·c₁(2t+1)/2 = **0.017422·D·(2t+1)**.

| t | c_r (u) D 1.36 / 1.47 | **λ_r** D 1.36 / 1.47 | 247 (D 1.3635) |
|---|---|---|---|
| 1 | 0.0711 / 0.0768 | **0.405 / 0.438** | c_r 0.0713 ✓ |
| 2.5 | 0.1422 / 0.1537 | 0.810 / 0.876 | 0.1425 ✓ |
| 8.5 | 0.4265 / 0.4610 | 2.431 / 2.628 | 0.4276 ✓ |

(t is the solution row sup|f_τ|/a: **POD**.)

### 3.3 Effect on the border scalar and the bordered inverse. Status **REDUCED** (formula exact; norms POD)
In the A1 form [[𝓛, b],[l, 1]] with 𝓛 = L_int + E_int, s = 1 − l(𝓛^{−1}b). λ_r acts on the interior unknown through the exterior map: μ′(τ₀) is a functional of the exterior H-part, and the exterior H-part is B_ext-bounded by the trace. So ‖λ_r‖_int ≤ |λ_r|·B_ext. With that:
- **s̃ = s − λ_r(𝓛^{−1}b),  |s̃ − s| ≤ 0.0993·D(2t+1)·B_ext·‖𝓛^{−1}b‖;**
- ‖bordered^{−1}‖ ≤ ‖𝓛^{−1}‖ + (1 + (‖l‖ + ‖λ_r‖)‖𝓛^{−1}‖)(1 + ‖𝓛^{−1}‖‖b‖)/|s̃|  (A_ROUND4 l.604 with l → l̃);
- ΔZ1: only through this inverse factor, since λ_r is linear and exact. ΔZ2 = 0.

Planning instance (B_ext = 89, A_ROUND4 l.1907; t = 1; D = 1.47): ‖λ_r‖ ≤ 39.0. So |δs| ≤ |s|/2 iff ‖𝓛^{−1}b‖ ≤ 0.0128|s|.
- A_ROUND4 5.4 has ‖b_Q‖ ≤ 2.0e-3|C|, so this is plausible, but **‖𝓛^{−1}b‖ and |s| are interior-certificate outputs (POD)**.
- Lever if the condition fails: c_r ∝ ℓ_r. Halving ℓ_r halves λ_r. The price is a doubled ramp slope in C_W^ϕ; 247 §1.3 shows C_W^ϕ is m-driven (2Q̄/πL), so the price is second order.

## Summary
| item | status | key numbers |
|---|---|---|
| 1.1 E₀ f_D part | **CLOSED (rigorous, iv)** | E₀_D ≤ 0.858404·A = 1.38048·D: **1.8775 (D 1.36) – 2.0293 (D 1.47)**; exact 0.8577A |
| 1.2 E₀ remainder lemma (SR_η + P_η) | **PROVED** | m₁(t) = (2\|t\|/π)e^{at}K₁(a\|t\|) exact; sup\|y\|Φ, sup\|y\|K_c ≤ e^{−½}/√(2π) = 0.24197; E₀^P ≤ sup\|ητ′\| + 0.24197‖τ′‖_{L¹η} |
| 1.3 E₀ remainder size | **IND** (stand-in, N not converged) | SR_η 0.60 (N384 0.99); trace 2.1–2.3; direct sup\|ηf\| 2.05–2.32. Structure total ≈ 5.0–5.3 vs demand ≥ 51.6 (20F₀): **×10 margin** |
| 1.4 rigorous E₀ inputs | **REDUCED → POD** | slice rows incl. y-moment (242 energies), trace rows τ′, F_tr |
| 2.1 Lemma DL: ∫p_q dy = −∫T₁₁dy | **PROVED (by hand)** under (H); H2/H3 CLOSED on X-ball; H1 REDUCED | P ≡ 0 ⇒ μ_quad(ext) = 0 exactly |
| 2.2 rate | **CLOSED** given (H) | \|∫p_q dy\| ≤ π√2‖v‖²x^{−½} (0.314 at R₀); physical ≈ 1.137D²x^{−½} (IND) |
| 2.3 c₀ | **PROVED**: 2πc₀ = ∮n·𝓡 (residual flux); border row **CLOSED (structure)**: eliminated, δs = 0, ΔZ = 0 | interface-pressure convention check OPEN; erratum 247: ∂ₓ∫c₀log r = πc₀ |
| 3 c_r row | definition **CLOSED**, linear (no Z2); effect on s **REDUCED** | λ_r = (√π/2)μ′(τ₀) ≤ 0.0993D(2t+1): 0.405–0.438 (t 1), 2.43–2.63 (t 8.5); \|δs\| ≤ ‖λ_r‖B_ext‖𝓛^{−1}b‖; needs ‖𝓛^{−1}b‖ ≤ 0.0128\|s\| (planning B_ext 89) — POD |

Remaining: POD slice/trace rows for E₀; writing out H1; the interface-pressure convention line; ‖𝓛^{−1}b‖, |s| and B_ext from the interior certificate (together with t).

## Referee 253/254/255/256
- R1 E₀_D: 0.858404·1.608196 = 1.38048 ✓; A = 1/√(4π·2/65) = 1.608196 ✓. CLOSED (iv) accepted.
- R2 **Lemma DL checked.** ∫K₁₁(t,y)dy = [−y/(t²+y²)] = 0 ✓, slice L¹ = 2/|t| ✓; symbol p̂ = −ξ_iξ_jT̂_ij/|ξ|² gives −T̂₁₁ at ζ = 0 ✓. FFT test (random-ish T, 1024², periodic): ∫(p+T₁₁)dy constant in x to 1e-15 (= zero-mode artefact), i.e. the polynomial is a constant and the far-field step (a) is what makes it 0. Proof accepted; H1 REDUCED as stated.
- R3 **c₀ argument: one gap.** "F̃ = 0 ⇒ 𝓡 = 0 ⇒ c₀ = 0" is asserted, not shown: a zero of F̃ a priori only gives 𝓡 = c₀∇log r (exterior), which is self-consistent with 2πc₀ = ∮n·𝓡 for **any** c₀. Needed: either (i) show F̃'s exterior rows force the log coefficient to 0 (e.g. p's far-field class excludes log r), or (ii) note that such a zero is still an NS solution with pressure p − c₀log r and then c₀ = 0 by the momentum balance of that solution. Write one of these. Also ℓ₀ depends on R off-solution — fix R in the definition.
- R4 Interface-pressure convention: agree OPEN.
- R5 E₀ remainder IND on a non-converged stand-in (N192→N384 moves SR_η 0.60→0.99); the ×10 margin is robust to that.
Verdict: 1.1 CLOSED; DL PROVED (H1 REDUCED); c₀ PROVED modulo R3; c_r REDUCED.
