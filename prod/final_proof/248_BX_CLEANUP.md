# 248 — Lemma BX cleanup: M[f₀]k₁ routing (Z1, not Z2), the κ_d drift row, T_G redone in absolute units with |η|-drift, C_mv(η_b) and C_g

Parameters: ν = 2/65, D = 1.3635, A = 2.19276, R₀ = 200, β = 13, e₀ := R₀^{−½} = 0.0707107, T = βA√ν = 5.00027, η_c = 31.6, E_max = −135.5198 (236, arb).
Inputs: 199 §1, §5 + Ref.; 228 §3; 234 §1–3 + Ref.; 236 + Ref.; 237 + Referee (the four items fixed here); A_ROUND4 l.1336, l.1379–1411, l.1806–1812.
Scripts (scratchpad `a248/`, OMP_NUM_THREADS=1, all < 2 min):
- `cmv248.py`: arb, C_mv(L) for plateau |η| ≤ L.
- `blin248.py`: arb, B_lin at given η_b.
- `tg248.py F0 F1 B0 label`: float grid, T_G with |η|-drift, exact geometry, κ acting on ∂_τΨ. About 20 s per row; `run.sh` loops over rows.
- `cg248.py`: scipy quadrature, IND, C_g heat model.
- `rem248.py ORBIT D radii`: 234's rem234 + restricted-drift rows, IND.

## 1. Routing of M[f₀]k₁: it is Z1-type (part of DF(x̄)), not Z2. Status: **labelling FIXED; constants moved; downstream Γ₁/loop/b0_A rescale REDUCED**

### 1.1 Decision
- A_ROUND4 l.1808 ("these M[f₀] terms belong to Z2 only") and Ref. 19 (l.2231) are **wrong as labels**. f₀ = f₀[x̄] is the orbit's own k = 0 mean-deficit coefficient (234: f₀ = f_D + f_r, size ≈ A).
  - So −f₀k₁, e^{−τ/2}f₀∂_τk₁ and the drift b∂_ηk₁ (b = e^{−τ/2}∫₀^η ∂_τf₀) are **linear in the unknown k₁, with an O(1) coefficient fixed by x̄**.
  - They are part of DF(x̄). Putting them in Z2 (a coefficient × r²) would require f₀ ∈ ball radius; that is incompatible with Y ~ 6e-7 (Referee 237).
- They also cannot go into Z1 as a Neumann perturbation of L₀^{−1}. That route would need B_lin·‖e₀M[f₀]‖ < 1, i.e. 3.9e3 × O(0.3) ≫ 1.
- **Correct placement:** in the tail block {x ≥ R₀, |η| ≥ η_b}, the approximate inverse A† uses the inverse of **L₀ + e^{−τ/2}M[f₀[x̄]]** itself. Its barrier bound is Lemma T_G (§3), which absorbs M[f₀] exactly (Grönwall, not Neumann).
  - The Z1 contribution of M[f₀[x̄]] is then **0 by construction**.
  - The residual Z1 is only the mismatch between the coefficient rows used in T_G and f₀[x̄]. It is also 0 when the rows are sups of f₀[x̄] itself.
- **Z2 keeps only the genuinely quadratic pieces:** M[δf₀]k̄₁ + M[δf₀]δk₁ (δf₀ from the ball). Its constants are the same structure per unit ball radius: e₀(sup|δf₀| + sup|∂δf₀|) and drift e₀ sup|∫∂_τδf₀|.
  - It uses the barrier constant B_tail, not B_lin.

### 1.2 What moves

| constant | 237 used | now | where |
|---|---|---|---|
| tail-inverse barrier constant in Γ₁, loop, b0_A, A_norm, η_k (the "linear" chain) | B_lin = 3.47e3 (c = 0) | **B_tail = B_{T_G}(F₀, F₁, B₀ of x̄)**: 1.32e4 (row E, IND); 6.3e14 (route R, floor) | §3 table |
| b0 boundary factor (199 §5, 2.03e4 with static c = 0.423) | 2.03e4 | superseded by B_tail (same object: e^{0.2η_b²}C_mv·Mf·e^{G}/(1−ε_f)) | — |
| Z2 / Lip_DF, M-part | c·B (flat c, per ‖q‖_e) | B_tail · e₀(1 + 1 + β√(νR₀)·1) per unit ‖δf₀‖ (rows of δf₀ normalised to 1) | — |
| Z1, M[f₀]-part | "0 (in Z2)" | **0 (in A†)** | — |
| skew in Γ₁ (√2 cell) | P·e^{−117.1+2·8.15} = P e^{−100.8} | **P·e^{−117.1+2 ln B_tail}**: e^{−98.2}P (E); e^{−49.0}P (R floor) | 236 §3 |

- The "δ_p-free linear constants" claim of 237 §1 is **withdrawn**. What survives is weaker: the linear chain does not depend on δ_p (C_τ is no longer the drift source, §2). It does depend on (F₀, F₁, B₀) of x̄ through B_tail.
- Recompute Z1? The numeric Z1 entries that carried B_lin (Γ₁ skew, b0_A's boundary factor) scale by B_tail/B_lin.
  - For row E: B_tail/B_lin = 1.32e4/3.88e3 = **3.41**. Against 199's static 2.03e4 the factor is 0.65, so b0_A improves.
  - For route R: the factor is 1.6e11. The b0_A entry of the Γ-chain then fails unless its window weight absorbs e^{34}. **Not recomputed here**: the b0_A formula (r8c `b0A()`) takes the boundary factor as an input. Rerun: `R8_G=0.93065 … agrp_r8c.py` with the new factor, POD-light.
- (H7) of 237 is replaced by (H7′): "M[f₀[x̄]]k₁ is in A†'s tail block, with bound T_G". Status: **structural, CLOSED** (it is the definition of A†). The numbers are REDUCED to the rows (F₀, F₁, B₀) of x̄.

## 2. κ_d: the |η|-proportional drift coefficient. Status: **definition CLOSED; value IND 0.094 (restricted: ≈ 0.06); rigorous REDUCED (23.2 is a floor, not an upper bound)**

### 2.1 Definition (from the barrier, exact geometry)
- Drift term: b(τ,η)∂_ηk₁ with b = e^{−τ/2}∫₀^η ∂_τf₀ (A_ROUND4 l.1808). On Ψ = M e^{−βd} it costs |b|·β∂_ηd·Ψ, where ∂_ηd = νη(1 + νη²/x)^{−½} (= 0.4η/β in the quadratic form, bounded by √(νx)).
- With e^{−τ/2} = e₀e^{−(τ−τ₀)/2}:
  **drift cost ≤ κ_d · e^{−(τ−τ₀)/2} · βνη(1+s)^{−½},  κ_d := e₀·B₀,  B₀ := sup_{τ≥τ₀, |η|≥η_b}|∫₀^η ∂_τf₀ dη′|.**
- Only |η| ≥ η_b enters, since the lemma's domain is |η| ≥ η_b. 234's B₀ is the sup over all η.

### 2.2 Values

| source | B₀ | κ_d | status |
|---|---|---|---|
| 234 IND (R = 100 stand-in, all η) | 1.334 | 0.0943 | IND |
| **restricted to \|η\| ≥ 4.85** (`rem248.py`, r = 40–80, N192/N384) | **0.51–0.88** | **0.036–0.062** | IND; the r = 95 ring gives 1.03–1.30 = cut-off edge (as in 234) |
| large-η limit \|∫₀^{±∞}\| (b_∞ proxy) | 0.03–0.21, symmetric ± | — | IND (evenness of f₀ confirmed) |
| f_D part (234 §1, exact Oseenlet) | ≤ 8.6e-5 A = 1.9e-4 | 1.3e-5 | CLOSED (IND τ-sup, ∝ 1/X) |
| 234 route R, per-q row 6.42·‖q‖_e at ‖q‖_e = 3.62 | 23.2 | 1.64 | **not an upper bound**: 3.62 is the chain's *lower* floor on ‖q‖_e; IND ‖q‖_e is 2–9 |
| route R at ‖q‖_e = 9 (218 band) | 57.8 | 4.09 | same caveat |

### 2.3 Improving on 23.2 via the D-unit split
- The split is B₀ ≤ B₀[f_D] + B₀[f_r] = 1.9e-4 + 6.42‖q‖_e. The f_D part is already negligible, so **the split gives nothing further on the rigorous route**. 23.2 → 23.24 is the honest number, at the floor ‖q‖_e.
- A structural lever that is valid, but whose rows are not computed:
  - f₀ is even in η (symmetric orbit: I(+∞) = I(−∞) above).
  - The flux identity gives ∫_ℝ∂_τf₀ = ∂_τM, with M = ν^{−½}·(slice deficit flux). For f_D, ∂_τM = 0 exactly (234: slice flux ≡ D).
  - Hence, for |η| ≥ η_b: |∫₀^η ∂_τf₀| ≤ ½|∂_τM_r| + sup_{η′≥η_b}|∫_{η′}^∞ ∂_τf_r|.
  - Both terms are f_r-only. The first is a data moment (Reynolds-stress flux defect, ∝ e^{2Reλ₁x}); the second decays (f_τ ~ η^{−4}, Round 9).
  - **Rows needed:** Φ_τ := sup|∂_τM_r| and T_∞(η_b) := sup_{η≥η_b}|∫_η^∞∂_τf_r|. IND proxies: ½Φ_τ ≲ 0.1, and T_∞ ≈ B₀(|η| ≥ η_b) above ≈ 0.5–0.9.
  - Rigorous version: apply 227 §2.2 to the η^{−4}-weighted τ-row (needs an E₂τ = sup|η²∂_τf_r| row). **OPEN (not attempted).**
- **Adopted:** κ_d = 0.0943 (IND, all-η B₀) for the planning row, and κ_d = 1.64 for the route-R row. §3 gives the admissible range: B₀ ≤ 76 (E flat rows) or ≤ 35 (R flat rows).

## 3. T_G redone: absolute ε_f, drift ∝ |η|, κ acting on ∂_τΨ. Status: **Lemma T_G′ PROVED; table CLOSED (float grid, IND-level); tail η ≥ 60 needs row E₀ ≤ 20F₀**

### 3.1 Lemma T_G′ (η-dependent coefficients)
Setting: x = R₀e^{τ−τ₀}, w = e^{−(τ−τ₀)/2}, D = {τ ≥ τ₀, |η| ≥ η_b}. Coefficients from §1:
- κ(τ,η) := 1 + e^{−τ/2}f₀ on ∂_τ, with |κ − 1| ≤ ε(τ,η) := w·e₀·min(F₀, E₀/|η|) (E₀ := sup|ηf₀|);
- zero-order |e^{−τ/2}(f₀ + ∂f₀-terms)| ≤ c₀w with c₀ = e₀(F₀ + F₁);
- drift as §2.1.

Base margin m₀(x,η) = (x/r)β[d(1−2νβ)+ν] − 1 − Tηe^{−η²/4} ≥ m* := m₀(R₀,η_b) > 0 on D (236: x-monotone, min at η_b).
Define
  rate(τ,η) := [m₀ − ε·β·∂_τd]/(1+ε) − [c₀w + κ_d w βνη(1+s)^{−½}]/(1−ε),  ∂_τd = x∂_xd|_η = νη²s/(2q(q+1)²), q = √(1+s),
  ℓ(τ) := sup_{|η|≥η_b}((1−θ)m* − rate(τ,η))₊,  G := ∫_{τ₀}^∞ ℓ.
If ε < 1 on D and G < ∞, then |k₁| ≤ B_TG·N·e^{−βd} with **B_TG = e^{0.2η_b²}·C_mv(η_b)·Mf((1−θ)m*)·e^{G}/(1−ε_f)**, ε_f = e₀F₀.

Proof (changes from 237 §2.2 only):
1. Insert Ψ = M(τ)e^{−βd}. Then κ∂_τΨ = κM′e^{−βd} − κMβ∂_τd·e^{−βd}. The second part differs from the κ = 1 margin by ≤ ε·β∂_τd·M. This term was **missing in 237**, and it grows like √(νx)·η/2 for large η.
2. The supersolution inequality is κM′ ≥ −(m₀ − εβ∂_τd − c₀w − drift)M + s. Since κ ∈ [1−ε, 1+ε], it suffices that
   M′ ≥ −rate·M + s/(1−ε). This is the case split of 237 §2.2 step 1: if the bracket is ≥ 0, divide by 1+ε; if it is < 0, divide by 1−ε. Both cases are ≥ rate.
3. rate ≥ (1−θ)m* − ℓ(τ) pointwise on D, by the definition of ℓ. The η-dependence enters **only through the sup defining ℓ**. M(τ) = E(τ)[K₀ + J(τ)] with E = exp∫ℓ is then a supersolution exactly as in 237 step 3 (E′/E = ℓ ≥ (1−θ)m* − rate).
4. Boundary, maximum principle and size as in 237 steps 4–5. ∎
- **What the lemma needs of the drift:** only ∫sup_η(drift − θm₀)₊ dτ < ∞. With the exact barrier, the drift cost is ≤ κ_dβ√(νx)w = κ_dβ√(νR₀), bounded. Near η_b it decays like w, while m₀ grows (0.04η², then ≥ 92.7 for η ≥ 60 at R₀). So ℓ ≤ C·w and G < ∞.
  - In the quadratic form (237 §2.4: 0.4κ_d|η|) the same holds, with loss ∝ κ_d²/θ.
- **Tail η ≥ 60** (not on the grid): ε ≤ e₀wE₀/η gives εβ∂_τd ≤ e₀E₀β√(νR₀)/2 = 1.14E₀. The drift is ≤ 32.2κ_d. Against m₀ ≥ 92.7, the grid (to η = 2000) shows **zero loss from η ≥ 60 for E₀ ≤ 20F₀** in every row below.
  - With flat ε = e₀F₀ for all η (no E₀ row), B blows up: ln B 123–1600 at H = 400. **So the E₀ = sup|ηf₀| row is required.**
  - f_D gives E₀ ≈ 0.86A = 1.9 (Gaussian limit). The remainder is **OPEN** (planning: E₀ ≤ 20F₀ is a very weak demand).

### 3.2 Table (`tg248.py`; η_b ∈ [4, 14] step 0.1 → 0.01, θ step 0.05 → 0.01; τ-grid to τ₀ + 30 (checked to +50: Δ ≤ 0.03); C_mv(η_b) from §4)

| row | F₀ / F₁ / B₀ | ε_f | κ_d | η_b | θ | m* | G | **ln B_TG** | B_TG | skew exp (√2 cell) |
|---|---|---|---|---|---|---|---|---|---|---|
| linear, c = 0 (= B_lin) | 0/0/0 | 0 | 0 | 4.85 | 0 | 0.270 | 0 | **8.264** | 3.88e3 | −100.6 |
| per-q as printed (237 inputs) | 1.931/2.007/1.334 | 0.137 | 0.094 | 4.90 | 0.20 | 0.296 | 0.69 | 9.33 | 1.13e4 | −98.5 |
| **E (IND, absolute, 234)** | **2.74/1.45/1.334** | **0.194** | **0.094** | 4.90 | 0.21 | 0.296 | 0.77 | **9.49** | **1.32e4** | **−98.2** |
| E, B₀ = 5 | 2.74/1.45/5 | 0.194 | 0.354 | 4.92 | 0.32 | 0.307 | 1.64 | 10.51 | 3.68e4 | −96.1 |
| E, B₀ = 10 | 2.74/1.45/10 | 0.194 | 0.707 | 4.92 | 0.39 | 0.307 | 2.96 | 11.95 | 1.54e5 | −93.2 |
| E flat, B₀ = 23.2 | 2.74/1.45/23.2 | 0.194 | 1.64 | 4.89 | 0.47 | 0.291 | 7.29 | 16.41 | 1.33e7 | −84.3 |
| E flat, B₀ = 40 | 2.74/1.45/40 | 0.194 | 2.83 | 4.87 | 0.52 | 0.281 | 15.95 | 25.16 | 8.5e10 | −66.8 |
| E flat, B₀ = 57.8 | 2.74/1.45/57.8 | 0.194 | 4.09 | 4.85 | 0.54 | 0.270 | 29.53 | 38.78 | 7.0e16 | −39.6 |
| E flat, B₀ = 72 / 76 / 80 | — | 0.194 | 5.09/5.37/5.66 | 4.85 | 0.56–0.57 | 0.270 | 43.7/48.2/53.0 | 52.96 / **57.50** / 62.28 | — | −11.2 / −2.1 / +7.4 |
| R flat (floor), B₀ = 1.334 | 9.18/8.21/1.334 | 0.649 | 0.094 | 4.96 | 0.40 | 0.328 | 3.96 | 13.81 | 9.95e5 | −89.5 |
| **R floor (234 route R)** | **9.18/8.21/23.2** | **0.649** | **1.64** | 4.86 | 0.49 | 0.275 | 24.09 | **34.08** | **6.3e14** | **−49.0** |
| R flat, B₀ = 32 / 40 | 9.18/8.21/— | 0.649 | 2.26/2.83 | 4.85–4.86 | 0.51–0.52 | — | 40.7/58.7 | 50.77 / 68.70 | — | −15.6 / +20.3 |
| R flat, B₀ = 57.8 (‖q‖_e = 9) | 9.18/8.21/57.8 | 0.649 | 4.09 | 4.84 | 0.55 | 0.265 | 105.0 | 115.1 | — | fails |
| route R at ‖q‖_e = 9 (F₀ = 19.6) | — | **1.39 > 1** | — | — | — | — | — | **lemma void** (κ may vanish) | — | — |

Readings:
- The loss is quadratic in κ_d: G ≈ 0.009·B₀². The optimal η_b stays ≈ 4.85–4.96 for every row, so raising η_b never helps against an η-growing drift.
- **Admissible ranges (ln B < 57.76, √2 cell, 199's −133.9):** B₀ ≤ **76** at E-flat. At route-R flat, B₀ ≤ **≈ 35** (linear interpolation between 32 and 40).
  - With §4's backward cell (ln B < 64.4 at C_g = 4.51): ≈ 81 / ≈ 36.5.
- **Planning (E): ln B_TG = 9.49, skew e^{−98.2}.** Route R at its floor: 34.1 passes by 23.7. Route R at ‖q‖_e = 9 fails (ε_f > 1).
  - So the rigorous closure still needs a D-unit remainder bound (234 §2), exactly as for the Neumann step.
- Changes vs 237 §2.3–2.4: ε_f 0.1365 → 0.194 (+0.16 in ln B at planning); drift moved from flat to |η| (exact geometry), with source B₀ instead of C_τ; the ∂_τΨ term was added; C_mv(η_b) corrected.
  - 237's §2.4 "δ_p ≤ 34" row (κ_d = 0.0707·C_τ) is superseded, because δ_p no longer enters c at all (C_τ was the wrong source for the drift).
  - 237's ĉ = c/(1−ε_f) + ε_f m* was valid only for θ ≥ ε_f. This is now automatic, since ℓ is computed directly.

## 4. C_mv at η_b ≈ 4.85 and C_g for the backward cell. Status: **C_mv CLOSED (arb) — B_lin CORRECTED to 3.88e3; C_g IND (heat model) = 4.51, Oseen corrections REDUCED**

### 4.1 C_mv (`cmv248.py`, arb)
- C_mv = (1.7085418 + (8π)^{−¼}(4/3)·sup_{[L,L+3]}(η/2)|ψ′|)·e^{1.25}. Here ψ is the cos² cutoff with plateau |η| ≤ L and ramp width 3. The heat–Duhamel part is translation-invariant; only the OU drift term depends on L.
- **Which L:** the mean-value bound gives sup|ψu| ≥ |u| only where ψ = 1. So at the boundary |η| = η_b one needs **L ≥ η_b**.
  - 199's fixed ramp [3, 6] covers only |η| ≤ 3, which is below 5.58 and below 4.855. This is a latent defect of 199/237: C_mv = 8.465 was never valid at η_b > 3.
  - 237's "window [η_b−3, η_b]" is the same defect.

| L | sup(η/2)\|ψ′\| | C_mv |
|---|---|---|
| 1.855 (237's reading) | 0.911885 | 7.85874 |
| 3 (199) | 1.20387 | 8.46563 |
| **4.85 / 4.855** | 1.6812 / 1.68241 | **9.45756 / 9.46025** |
| 5.0 / 5.58 / 6.0 / 7.0 | 1.71997 / 1.87039 / 1.97944 / 2.23944 | 9.53833 / 9.85097 / 10.0776 / 10.6180 |

- **B_lin (`blin248.py`, arb):** at η_b = 4.855, m = 0.272574, Mf = 3.68005, C_mv = 9.46025. **B_lin = 3882.5 (ln 8.2642)**, against 237's 3474 (8.465 input; reproduced: 3474.04).
  - The argmin moves to 4.85 (3881.8), which is flat.
  - At 5.58: 8066 (199/237's fallback "≤ 2.03e4" is still an upper bound).
  - **Correction: 3.47e3 → 3.88e3 (×1.118, +0.11 in ln B).** All §3 rows already use C_mv(η_b).

### 4.2 C_g, backward parabolic cell (`cg248.py`, IND)
- Model: unit backward cell Q = [−1,0]×[−1,1] for u_t = u_yy. This rescales the Oseen cell [x − ρ²/ν, x]×[y − ρ, y + ρ] with ρ = 1/β and "time" x/(ρ²/ν).
- Cutoff χ = a(t)b(y): sin² ramp on t ∈ [−1, −1+t₁], cos² ramp on |y| ∈ [y₀, 1].
- Duhamel with one integration by parts:
  |u_y(0,0)| ≤ sup_Q|u|·[∬|Γ_y||χ_t + χ_yy| + 2∬|Γ_yy||χ_y|].

| t₁ \ y₀ | 0.2 | 0.35 | 0.5 |
|---|---|---|---|
| 0.3 | 5.05 | 4.90 | 5.20 |
| 0.5 | 4.89 | 4.72 | 4.99 |
| 0.7 | 4.70 | **4.51** | 4.73 |

- **C_g ≤ 4.51 (heat model, IND quadrature).** Gradient bound: |∂_yk| ≤ (C_g/ρ)·sup_Q|k| = 58.6·sup_Q|k|.
- **Threshold:** 2 ln B − 133.9 + βρ + ln(C_g/ρ) < 0 ⇔ **ln B < 64.41** (βρ = 1). With arb E_max −135.52 it is **65.22**. Compare 57.76 (√2 cell) and 58.57 (arb).
- Still REDUCED:
  - (i) The Oseen cell differs from the heat model by ν∂_x² (relative size (ν/ρ)² = 0.16 on the cell), by U − 1 on ∂_x, and by the transverse velocity. A perturbative Duhamel bound (C_g(1 + O(0.2))) is **not** done. Budget: C_g ≤ 10 still gives 64.0.
  - (ii) The strip x ∈ [R₀, R₀ + 0.19] must use the trace datum (237 §3), not done.
  - (iii) The quadrature is scipy dblquad (IND). An arb version is straightforward (smooth integrands away from (0,0); the Γ_yy singularity is off the support of χ_y).

## 5. Answers to the four referee items

| item | result | status |
|---|---|---|
| (1) Z1/Z2 labels | M[f₀[x̄]]k₁ is part of DF(x̄). It goes into A†'s tail block via T_G, so its Z1 contribution is 0 by construction. Z2 keeps only M[δf₀]·. The linear chain uses B_tail, not B_lin: ×3.41 (E), ×1.6e11 (R floor). 199's static b0 2.03e4 is superseded (E: 1.32e4). 237's "δ_p-free linear constants" is withdrawn | **FIXED** (labelling, A† structure); b0_A/Γ₁ numeric rerun with B_tail **REDUCED** (script input change only) |
| (2) κ_d | κ_d = e₀·sup_{τ, \|η\|≥η_b}\|∫₀^η ∂_τf₀\|; drift cost κ_d w βνη(1+s)^{−½}. IND 0.094 (all η), 0.036–0.062 (\|η\| ≥ 4.85). Route-R 1.64 is the floor ‖q‖_e = 3.62, **not an upper bound**; 4.09 at ‖q‖_e = 9. The D-unit split gives no gain (f_D part 1.3e-5). Evenness + flux identity reduce it to Φ_τ and T_∞(η_b) | definition CLOSED; value IND; rigorous **REDUCED** (rows Φ_τ, T_∞/E₂τ OPEN) |
| (3) T_G, ε_f 0.194, drift ∝ \|η\| | Lemma T_G′ PROVED for η-dependent coefficients (ℓ(τ) = sup_η loss; needs ∫ℓ < ∞). The new ∂_τΨ term forces the row E₀ = sup\|ηf₀\| ≤ 20F₀. **ln B_TG: 9.49 (E), 34.1 (R floor)**. Range B₀ ≤ 76 (E), ≲ 35 (R); ε_f > 1 at ‖q‖_e = 9 (void) | lemma **PROVED**; table **CLOSED (float grid, IND-level)**; E₀ row **OPEN** (planning 1.9 ≪ 20F₀) |
| (4) C_mv(4.855), C_g | C_mv must have plateau ⊇ \|η\| ≤ η_b. C_mv(4.855) = 9.46025, so **B_lin = 3.88e3 (corrected from 3.47e3)**. This also invalidates 8.465 at 199's η_b = 5.58 (there it is 9.851; b0 8.07e3 at c = 0). C_g = 4.51 (heat model), threshold ln B < 64.41 | C_mv **CLOSED (arb)**; C_g **IND**, Oseen corrections REDUCED |

Net: BX's tail constant at planning rows is ln B_TG = 9.49 (skew e^{−98}). It is 34.1 on the rigorous-structure floor (skew e^{−49}). Both pass the 57.76 threshold. The honest open items are:
1. a D-unit remainder bound for (F₀, F₁, B₀) (234 §2): without it, ‖q‖_e = 9 makes ε_f > 1;
2. the E₀ row;
3. the b0_A rerun with B_tail;
4. C_g's Oseen perturbation.
02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 247/248/249
Checks: arithmetic re-done by hand; `pi1zk249_arb.py 5 600` rerun (all four modes certified, c₁ ≤ 12.885114 ± 1.4e-5, tail 8.675: reproduced); `comp247.py` read (ramp slope 15/8·q(R₀)/ℓ_r does enter the window sup, line 26).

**247.**
- (a) Completion: div U = 0 and (∂ₓ−νΔ)∇ψ + ∇p_σ = 0 are correct. "Exact Oseen" holds only relative to the equation u_σ itself satisfies. If u_σ is the parabolic (∂ₓ−ν∂_y²) column, the ν∂ₓ²u_σ defect is 227's ε_ell. The doc says so; the label "no Z1 defect" should read "no NEW Z1 defect". ACCEPT.
- (b) Endpoint log: the finding is correct. The reroute is correct: c_r = q(R₀)ℓ_r/2 = Sm′/2 = 0.0713, and Q̄ = 2Sm + c_r = 0.4514 checks. A C¹ ramp would already suffice, so C² is harmless.
- (c) Lemma §1.2: the window split and the IBP constant 2Q̄/(πL) (Q̄/πL from the boundary terms + Q̄/πL from the bulk) check out.
  - Gap: ψ_loc is defined via slice mass, and the slice mass is only matched for x ≥ R₀. Exterior points with x < R₀ (|y| large) are not covered by the "zero slice mass" statement. Minor: add it to the ψ_loc REDUCED item.
- (d) Z2 = 1440 + 302.9 + 36.7 = 1779.6 and Y = 6.68e-7·1440/1780 = 5.40e-7: both check. The 4.7× rise over 235 is plausible (m-driven far flux). Status CLOSED (IND) given (t, t₂) is fair.
- (e) Riesz slice identity: I checked the sign and the symbol. p̂_q(ξ,0) = −T̂₁₁(ξ,0), so ∫(T₁₁+p_q)dy has x-FT supported at 0. This is **correct**, and it does not contradict 218/235.
  - The Lamb-form identity holds for the TRUE pressure. Its extra ∂ₓ∫yT₁₂ / η-moment is balanced by the linear y-momentum terms; it is not a genuine quadratic source.
  - Two points must be stated:
    - (i) ∫ c₀ log r dy diverges. So the "∂ₓ∫ = 2πc₀" statement needs a regularised (differenced) slice. c₀ = 0 must be imposed or subtracted **before** slicing.
    - (ii) The decay lemma is correctly marked OPEN. ΔZ2_μq = 0 stays REDUCED; keep the fallback.
- Verdict 247: accepted as REDUCED/IND as labelled.

**248.**
- (a) Putting M[f₀[x̄]] in A†'s tail block is legitimate: A† is any injective bounded operator. But "Z1 contribution 0 by construction" holds for the **diagonal tail block only**. The following are Z1 terms and are not accounted:
  - core↔tail coupling of M[f₀] across the η_b interface;
  - the cut-off commutator with the drift b∂_η;
  - the boundary datum at |η| = η_b fed by the core.
  Demand: an off-diagonal row. Status: REDUCED, not FIXED.
- (b) Numbers check:
  - B_tail/B_lin = 3.40;
  - skew −117.1 + 2·9.49 = −98.1 and −117.1 + 2·34.08 = −48.9;
  - κ_d = e₀B₀ (0.0943; 1.64 with 6.42·3.62 = 23.24);
  - εβ∂_τd ≤ 1.140·E₀.
  The missed ∂_τΨ term is real. The E₀ row is correctly OPEN.
- (c) C_mv = (1.70854 + 0.44664·(4/3)·1.68241)e^{1.25} = 9.460 checks. The 3.0 value reproduces 8.465. The latent defect is **confirmed**: 199's plateau |η| ≤ 3 does not reach η_b = 5.58, so 199's b0 used 8.465 where 9.851 was needed. It is still covered by 2.03e4.
- (d) B_lin scales linearly with C_mv (1.1176 = 3882.5/3474), which is consistent. The C_g threshold (2 lnB < 133.9 − 1 − ln 58.6 → 64.41) checks. C_g is IND.

**249.**
- The reduction is correct:
  - the Leray single-valued q gives ψ₀ ≡ 0 on [1,20];
  - the tail bound h_m ≤ (r/20)^m and 200/(m+1) ≤ ρ_b²/m both verified;
  - modes are orthogonal, so sup_m is legitimate.
- c_z = 12.8852 is **CLOSED** (arb reproduced).
- K*: the float sweep is REDUCED, and the doc correctly flags that c₁/T1–T3 are C¹-cut values.
- 105 diff: consistent with the doc. Cosmetic issue: the §4 insert splices into a bold sentence (the "**…restricted to |k| < K.** **[v55 …**" run-on); fix the markup.
- The Y_e slots of z_K remain OPEN, as stated.
