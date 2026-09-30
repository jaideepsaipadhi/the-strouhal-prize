# 243 — The a₀^W and e_α rows for w_A on x ≥ R₀ from group A's similarity rows; Lemma G evaluated

Inputs: 232 §2 (Lemma G, c_ρ, weight W¹), 213 §3.2–3.3 (the 3.4√L growth), 220 §2, 229, 205 §4, 195 §3 (Theorem A, conditional on A-i…A-vi),
A_ROUND4 R16 §2 (l.1880: velocity and vorticity rows in similarity form), R17b-2 (uncapped W for the k = 0 rows), re65/agrp_r8c.py
(final weight λ₀ = 0.98, core R = 6, γ = 6.92; c_f = 0.941412).
ν = 2/65, R₀ = 200, W² = (1 + r)(1 + r − x₁) (uncapped), A = 2.19276, sup_{x≥R₀}|u_D| ≤ A/√x (0.155 at x = 200).
Script: `scripts/a243/rows243.py` (mpmath, float quadrature, **IND**; < 1 min, one thread).

## 0. Verdict
| item | status | value |
|---|---|---|
| Diagnosis of 213's growth | **CLOSED** | 213 inverts Y₀ on the whole exterior with data G = sup W²\|g\|. That data class carries slice mass ~ x^{−1/2}, so ∫ along the wake gives √L. w_A is not in that class: Theorem A bounds sup_τ‖φ_A‖_w, and this makes f = ∫φ uniformly bounded (below). |
| 1 a₀^W row for w_A on the half-plane x ≥ R₀, BL velocity | **CLOSED as a formula**; the constant is **IND** (it equals c_f·(1 + 1/R₀)^{1/2}, and c_f is arb) | W\|u₁\| ≤ **0.9438·N0**; W\|u₂\| ≤ **0.0124·√(N0·N1)** + source row |
| 1′ non-BL Biot–Savart defect, and the region {r ≥ R₀, x < R₀} | **REDUCED / OPEN** | the defect has window-L² rows only (r8b K = 1.0975 D); the sup needs Agmon on them. The upstream/lateral region is not in any similarity chart (A_ROUND4 l.307): **OPEN** |
| 1″ e-row (bonus) | **CLOSED as a formula** (Agmon) | W\|ω_A\| ≤ **0.4041·√(N0·N1)** |
| 2 e_α (α = ½) row | **REDUCED**: the lemma is closed with explicit constants; the inputs N1, M2 are second-level (Γ₁ dispute) and σ is a data row | e_α ≤ 5.766·√(G(3G + H2)) with G, H2 linear in (N0, N1, M2, σ, a); §2.4. Instance: **32.6·N0** (σ = 0), 47.1·N0 (σ = N0) |
| 3 Lemma G on x ≥ R₀ + 2.5 | **REDUCED** (inherits 2) | sup W\|∇w_A\|_F ≤ **102·N0** (σ = 0) / 143·N0 (σ = N0); unweighted on r ≥ 200: ≤ 7.2·N0 / 10.1·N0. **e_α is ~90% of it.** |
| Collar R₀ − ½ ≤ r, x ≤ R₀ + 2.5 | **OPEN** (interface rows, A-iii) | Lemma G needs rows on B_{1/2}, and the Morrey step needs them on B₂ |

Here the group-A norm is the row vector
- N0 := sup_{τ≥0}‖φ_A(τ)‖_w (first level; Theorem A: ≤ Γ·data),
- N1 := sup_τ‖∂_ηφ_A‖_w (second level: Γ₁, DISPUTED/conditional, 195 §3),
- M2 := sup over unit τ-windows of (∫‖∂_τφ_A‖²_w dτ)^{1/2} (maximal regularity, second level),
- σ := sup_m W(m)‖g_A‖_{L²(B₂(m))} (the local L² of the w_A vorticity forcing; a data row).

φ_A = ν^{1/2}xω_A, η = y/√(νx), τ = ln(x/R₀), φ_A odd in η (Fix(S)). The weight is w = e^{η²/4} for |η| ≤ 6 and ~|η|^{6.92} beyond. All norms are full-line.
"In units of the group-A norm" below means per unit N0, with N1 = 1.63·N0 and M2 = 3.97·N0. These ratios are n1/n0 and m2/n0 from
out_agrp_r8c_65.txt (λ₀ = 0.98, transferred: n0 5.260, n1 8.548, m2 20.896 per D). They are **as quoted**: that the r8c n1/m2 are these sup/window rows
must still be confirmed, and n1 inherits Γ₁. A pessimistic instance (3.0, 8.0) is also shown.

## 1. The a₀^W row (velocity) for w_A

### 1.1 Why it does not grow
- BL relation: u₁ = x^{−1/2}f, with f(τ, η) = ∫_η^∞φ dη′. This holds because φ is odd, so ∫_ℝφ = 0 and f is even and → 0.
- Cauchy–Schwarz in the weight: |f(η)| ≤ ‖φ‖_{w,(η,∞)}T(η)^{1/2} ≤ 2^{−1/2}N0·T(|η|)^{1/2}, with T(η) := ∫_η^∞w^{−1} (T(0) = 2c_f²).
- On the half-plane x ≥ R₀ (exact, no sector restriction):
  - r − x ≤ y²/(2x) = νη²/2;
  - 1 + r ≤ x(1 + (1 + νη²/2)/x).
  - Hence W²/x ≤ (1 + (1 + νη²/2)/R₀)(1 + νη²/2).
- **W|u₁| ≤ sup_η[(1 + (1+νη²/2)/R₀)(1 + νη²/2)T(η)/2]^{1/2}·N0 = 0.9438·N0.** The sup is at η ≈ 0, where the value is c_f(1 + 1/R₀)^{1/2}. For large η the
  factor ~|η|·|η|^{−2.96} → 0. The bound is **uniform in x**. Compare 213: the Y₀-inverse with W^{−2} data gives 3.4√L.
- Transverse velocity (BL, exact in the OU form): ψ = √ν∫₀^ηf. The OU equation ∂_τf = f″ + (η/2)f′ + f/2 + S_f gives ∂_τ∫₀^ηf = φ + ηf/2 + ∫₀^ηS_f. So
  **u₂ = −√ν(φ + ∫₀^ηS_f)/x**. Agmon (odd φ, w increasing in |η|) gives |φ(η)|² ≤ N0·N1/w(η). Hence W|u₂| ≤ √(ν/R₀)·1.0025·√(N0N1) + (S_f row)
  = **0.0124√(N0N1)** + source. This uses N1 (second level).

### 1.2 What is not covered
| piece | status |
|---|---|
| non-BL Biot–Savart defect (O(√(ν/x)) relative, A_ROUND4 R7 item 3) | window-L² rows exist (r8b: ‖Du‖_J ≤ 1.0975 D); a sup needs Agmon in η on them (needs ∂_η of the defect, third-level-type). **REDUCED** |
| ∫S_f in u₂ | data row (Gaussian-localised source). **REDUCED** |
| {r ≥ R₀, x < R₀} (upstream, lateral) | Theorem A has no chart there (A_ROUND4 l.263/307). The leading term would be the potential flow of the w_A flux. The w_A flux is 0 once A1 borders it into u_D, so the leading term would be dipole-order (W\|u\| ~ r^{−1}). **Not written: OPEN** |
| x ∈ [R₀ − ½, R₀] (Lemma G ball) | interior side; the 229 truncated C_u^W = 63 row covers r ≤ R₀. **Interface matching OPEN** (A-iii) |

## 2. The e_α row (α = ½)

### 2.1 Morrey, 2-D, p = 4 (explicit)
GT Lemma 7.16 is applied on S = B_δ(mid), δ = |z − z′|/2. The factor is d²/(2|S|) = 2/π. With the rearrangement ∫_S|z − ·|^{−4/3} ≤ 3πδ^{2/3}:
  **|ω(z) − ω(z′)| ≤ C_Mor|z − z′|^{1/2}‖∇ω‖_{L⁴(B_{1/2}(mid))}, C_Mor = (4/(π√2))(3π)^{3/4} = 4.8428**   (|z − z′| ≤ 1). **PROVED.**

### 2.2 L⁴ from local H² (explicit)
- Ladyzhenskaya (½-form, 195 §2) is applied to χ∇ω, with χ = 1 on B_{1/2}, supp χ ⊂ B₁, |∇χ| ≤ 3:
  ‖∇ω‖_{L⁴(B_{1/2})} ≤ 2^{−1/4}[G₁(3G₁ + ‖∇²ω‖_{B₁})]^{1/2}.
- Interior H² with ζ = 1 on B₁, supp ζ ⊂ B₂, |∇ζ| ≤ 1.5, |Δζ| ≤ 7.5. On ℝ², ‖∇²(ζω)‖ = ‖Δ(ζω)‖. Hence
  ‖∇²ω‖_{B₁} ≤ ‖Δω‖_{B₂} + 3‖∇ω‖_{B₂} + 7.5‖ω‖_{B₂}.
- **Δω from the exact steady Oseen form** (w_A is the k = 0 part, so τ is a space variable): ∂ₓω − νΔω = s. Hence
  **Δω = ν^{−1}(∂ₓω − s)**, with s = g_A − u_D·∇ω − v_A·∇ω_D. This uses only ∂ₓω, so M2 is enough and no third level is needed. It is the
  ν^{−1} = 32.5 in this step that makes e_α large.
  - |s| ≤ |g_A| + 0.155|∇ω| + |∇ω_D||v_A|;
  - sup|∇ω_D| ≤ A/(2νx^{3/2}) = 1.26e-2 at x = 200;
  - ‖v_A‖_{B₂} ≤ √(4π)·a/W.
All steps are **PROVED** (constants explicit).

### 2.3 Local L² ↔ similarity rows (exact change of variables)
- ω = ν^{−1/2}x^{−1}φ, ∂_yω = ν^{−1}x^{−3/2}φ′, ∂ₓω = ν^{−1/2}x^{−2}(∂_τφ − (η/2)φ′ − φ).
- Jacobians: dy = √(νx)dη; dx = x dτ, so the x-extent 4 of B₂ is a τ-interval of length ≤ 4/x, which lies inside one unit window.
- The η-window has half-width δ = 2/√(ν(x₀ − 2)) (0.81 at x₀ = 202.5), so ‖·‖_{L²(η-window)} ≤ N/√w(max(|η₀| − δ, 0)).
- W over B₂: W² ≤ (x₀ + 3 + νη̄²/2)(1 + νη̄²/2), with η̄ = |η₀| + δ.
- Sup over η₀ ∈ [0, 60] (rows243.py). At **x₀ = R₀ + 2.5 (the worst case; every coefficient decreases in x₀)**:
| local quantity (times W(mid)) | coefficient |
|---|---|
| ‖ω‖_{B₂} | 1.318 N0 |
| ‖∂_yω‖_{B₂} | 0.5308 N1 |
| ‖∂ₓω‖_{B₂} | 0.04701 M2 + 0.00811 N1 + 0.00658 N0 |
At x₀ = 400 these are 1.090, 0.311, 0.0275/0.0029/0.0027; at x₀ = 2000 they are 0.717, 0.091, 0.0080/0.0003/0.0004.

### 2.4 The row (x₀ ≥ R₀ + 2.5, weight W¹, min(W, W′) ≤ c_{1/2}W(mid), c_{1/2} = 1.4160)
Let
- G := 0.5308N1 + 0.04701M2 + 0.00811N1 + 0.00658N0 (this is W‖∇ω‖_{B₂}, and it bounds G₁),
- X := 0.04701M2 + 0.00811N1 + 0.00658N0,
- Lap := 32.5[X + 0.1549G + 0.0445a + σ],
- H2 := Lap + 3G + 9.887N0.
Then
  **e_α ≤ 1.4160·4.8428·2^{−1/4}·√(G(3G + H2)) = 5.766·√(G(3G + H2)).**
| instance (per N0) | a | e | G | Lap | H2 | **e_α** |
|---|---|---|---|---|---|---|
| N1 1.63, M2 3.97, σ 0 | 0.960 | 0.516 | 1.072 | 13.49 | 26.59 | **32.6** |
| N1 1.63, M2 3.97, σ 1 | 0.960 | 0.516 | 1.072 | 45.99 | 59.09 | **47.1** |
| N1 3.0, M2 8.0, σ 1 | 0.965 | 0.700 | 1.999 | 57.19 | 73.07 | **72.5** |
Status: **REDUCED.** The lemma and its constants are explicit (IND sup over η₀, float quadrature of T and w). The open parts are:
- N1 and M2 are Theorem-A second-level rows (Γ₁ DISPUTED/conditional, A-i);
- σ is a new data row (local L² of g_A);
- the r8c ratio identification is as quoted.
The 232 route (form norm Q ⇒ η-Hölder only) handles the y-direction alone: W[ω]_{½,y} ≤ ν^{−3/4}x^{−3/4}·1.0025·N1 = **0.256·N1**. The x-direction
then needs ∂_τφ′ (third level) or the Δ-route above. Hence the Γ₁-only route stays **OPEN**, as 232 said. The Δ-route replaces it at the price ν^{−1}.

## 3. Lemma G on x ≥ R₀ + 2.5
sup W|∇w_A|_F ≤ 8.01a + 4.71e + 2.83e_α (232, ρ = ½, α = ½):
| instance | 8.01a | 4.71e | 2.83e_α | **sup W\|∇w_A\|_F** | unweighted, r ≥ 200 (÷14.18) |
|---|---|---|---|---|---|
| σ = 0 | 7.69 | 2.43 | 92.2 | **102.3·N0** | **7.22·N0** |
| σ = N0 | 7.69 | 2.43 | 133.3 | 143.5·N0 | 10.1·N0 |
| pessimistic | 7.73 | 3.30 | 205.2 | 216.2·N0 | 15.2·N0 |
Reading:
- The a and e contributions are ≈ 10·N0. **e_α is ~90%**, and it comes from the ν^{−1}∂ₓω and ν^{−1}u_D·∇ω terms of Δω.
- A sharper direct gradient row would take ∇ω pointwise from ∂_τφ′ (third level) and skip the Hölder step. It would give ≈ 8.01a + O(1)·N1, so ~10·N0.
- Whether 102·N0 is harmless depends on ρ_A: 232 needs these rows to be ≲ 1e-2 in absolute size. With N0 ~ b0_A·Y (b0_A = 18.37, Y ≤ 1e-6),
  N0 ≲ 2e-5, so sup|∇w_A| ≲ 1.5e-4 on r ≥ 200. **Harmless if Theorem A's N0 is of residual size.** That is a statement about the NK ball, not a proof.
- Decay: all coefficients fall with x₀ (at x₀ = 2000: 29.6·N0 weighted).

## 4. Status summary
| item | status | numbers |
|---|---|---|
| a₀^W (BL velocity) on x ≥ R₀ | **CLOSED as formula; constant IND** (c_f arb) | 0.9438 N0 + 0.0124√(N0N1) + S_f row; no growth |
| defect / upstream-lateral region / collar | **REDUCED / OPEN / OPEN** | §1.2 |
| e (bonus) | **CLOSED as formula** | 0.4041√(N0N1) |
| e_α | **REDUCED** (second-level rows, σ, collar) | 5.766√(G(3G+H2)); 32.6 N0 (σ = 0) |
| Lemma G output | **REDUCED** | 102 N0 weighted; 7.2 N0 unweighted on r ≥ 200 (x ≥ 202.5) |
| Γ₁-only Hölder route (232) | **OPEN** (x-direction needs third level) | y-part 0.256 N1 |
No doc other than this one was edited. Script: scripts/a243/rows243.py.

## Referee 242/243 (hostile; 243 part)
Checks: c_f(1+1/R₀)^{1/2} = 0.941412·1.0025 = **0.9438** ✓. C_Mor = (4/(π√2))(3π)^{3/4} = **4.8428** ✓. 1.4160·4.8428·2^{−1/4} = 5.766 ✓. Instance 1 recomputed: G 1.0716, Lap 13.49, H2 26.59, e_α **32.6** ✓. 2.83·32.6 + 7.69 + 2.43 = **102.3** ✓. 9.887 = 7.5·1.318 ✓.
| # | finding | severity | effect |
|---|---|---|---|
| R1 | Diagnosis of 213 (data class with slice mass x^{−½} ⇒ √L, versus odd φ ⇒ f = ∫_η^∞φ even, bounded by Cauchy–Schwarz with T(η)) is correct. Caveat: "φ odd" needs ∫_ℝφ = 0 **for every τ** (Fix(S) symmetry of the k = 0 part). That holds only if the w_A flux is exactly bordered into u_D (A1). Any residual flux adds a non-decaying f-constant. | minor | fine as conditional on A1. |
| R2 | **Row ratios, provenance.** Line 44 of out_agrp_r8c_65.txt (λ₀ 0.98, transferred: n0 5.260, n1 8.548, m2 20.896) is the right block, and the ratios are 1.625/3.973 ✓. But agrp_r8c.py `b0A()` shows these are **gain coefficients per unit data (Gw)**, i.e. upper bounds n0·data, n1·data, m2·data. They are not ratios of the actual rows. Specifically: n0 = Gw/(√g·q_e); n1 = √((Gw/(1−e₀C_T))² + n0²) is the **full H¹-type** norm (it includes n0, so it bounds ‖∂_ηφ‖ conservatively); m2 = c_τ·L_kJ + 1/q_e is a τ-window bound. So "N1 = 1.63 N0" is valid **only if N0 means the bound n0·data, not the true N0**. If the true N0 is below its bound, N1/N0 can be larger. | **moderate** | restate every "·N0" as "per unit (n0·data)". Then the instances are consistent. Status of the ratios: identification ✓, interpretation must be fixed. n1 still inherits Γ₁ (DISPUTED). |
| R3 | Headline e_α = 32.6·N0 uses **σ = 0**. g_A is the w_A vorticity forcing, which contains the curl of the Reynolds stress of the k ≠ 0 harmonics (242's street). It is not negligible, and there is no bound for it at all. The σ = N0 row (47.1, Lemma G 143) is also a placeholder. | moderate | the headline should be 143·(n0 data) + 32.5·2.83·5.766·(σ-sensitivity). Quote Lemma G as a function of σ, not 102. |
| R4 | Δω = ν^{−1}(∂ₓω − s): this is correct for the steady k = 0 equation, provided s contains *every* mean-flow term (u_D·∇ω, v_A·∇ω_D, w_A·∇w_A self-interaction, and Reynolds stress). The quadratic w_A·∇ω_A term is omitted from the listed s. It is small at residual size, but it must be listed. | minor | — |
| R5 | Morrey/Ladyzhenskaya/cutoff constants are explicit and plausible. The ζ cutoff with \|∇ζ\| ≤ 1.5, \|Δζ\| ≤ 7.5 on B₁ ⊂ B₂ is achievable, but not exhibited. | minor | fine. |
| R6 | "Harmless if N0 ~ residual" (≤ 1.5e-4) is a statement about the NK ball, as the doc says. The absolute size is not certified. | — | as stated. |
Verdict on 243: the a₀^W formula is **CLOSED (formula)/IND constant** ✓. e_α and Lemma G are **REDUCED** ✓, with the corrections that the units are per (n0·data) and σ is the dominant unknown. The collar and the upstream region stay **OPEN**.
