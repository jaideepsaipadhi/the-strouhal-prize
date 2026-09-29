# MID_K0LIP — Lipschitz constant of the quadratic map in the mid_k0bud §4 norms, and an honest redo of the §5 NK cap (mid-k0-lip, round 1, awaiting referee)
Pure mathematics. The only computation was mid_k0lip_consts.py (float grid, under 2 s), which checks the hand bounds on the weight quotients and evaluates the caps. No MORNING_RUNS entry.
This item closes referee item E3 on mid-k0-budget.

## 0. Setting (as in mid_k0bud §4, with R-b for k≠0: ASM_NORM_RB, §10.2-KW)
- W² = (1+r)(1+t), with t = r−x₁ ∈ [0,2r]. Ŵ² = (1+r)(1+s), with s = tanh t (h = 1). V = (1+r)^σ. The domain is r ≥ 1.
- X_0 rows (uncapped W, per R1): e = sup W|ω₀|, a₀ = sup W|v₀| (v = ∇^⊥ψ), b₀ = sup W²|∇ω₀|.
- X_{k≠0} rows (Wiener sums, ρ = 1): a₁ = Σ|v_j|_{C^α_{Ŵ²V}}, b = Σ|∇ω_j|_{C^α_{Ŵ²V}}, d = Σ|j||ω_j|_{C^α_{Ŵ³V}}, and c = |Ω|.
- ‖x‖_X is the SUM of the seminorms. Y = Y0 + Y1, where Y0 = max(G, F, T) of the ONE k=0 quadratic term:
  - G = inf sup W²|flux|,
  - F = sup W³|pointwise|,
  - T = inf sup W²|Lamb tensor|.
- Quadratic map: N(x) = v·∇ω + Ω∂_sω. B_s(h,k) = B(h,k) + B(k,h), and Lip := sup ‖B_s(h,k)‖_Y/(‖h‖‖k‖), which equals Lip(DF) for the quadratic part.
- Which products land where:
  - The k=0 row receives ONLY the pairs (j,−j): (0,0) and (±1,∓1), plus |j| ≥ 2. (Ω∂_s)₀ = 0.
  - The "0×(±1)" products (one k=0 factor, one k=±1 factor) land in the k=±1 rows (Y1).
  - Both are treated below.

## 1. The k=0 row [PROVED, pointwise, hand]
Recall the representations. N₀ = Σ_j v_j·∇ω_{−j} = ∇·(Σ_j ω_{−j}v_j) (flux) = curl div(Σ_j v_j⊗v_{−j}) (Lamb, mid_k0bud §4; referee-verified).
- **G row.**
  - (0,0): W²|ω₀||v₀| ≤ e·a₀.
  - (j,−j), j≠0: W²/(Ŵ⁵V²) ≤ 2(1+r)^{−1/2−2σ} ≤ 1 (accepted §10.2-R1), and |j| ≥ 1.
  - Sym: G ≤ (e_h a₀_k + e_k a₀_h) + (d_h a₁_k + d_k a₁_h). **Max ordered-pair coefficient: 1.**
- **F row.**
  - (0,0): W³|v₀||∇ω₀| = (W|v₀|)(W²|∇ω₀|) ≤ a₀b₀.
  - (j,−j), j≠0: the quotient is c_F := sup W³/(Ŵ⁴V²) = sup [(1+t)/(1+r)]^{3/2}(1+r)^{1/2−2σ}/(1+s)².
    - **σ < 1/2: c_F = ∞ [PROVED].** Upstream (t = 2r, s → tanh 2r ≥ 0.96), the quotient is ≥ c(1+r)^{1/2−2σ}. The float check gives 7071 at r = 1e8 for σ = 1/4, i.e. ≈ r^{1/2}/√2. This is not only a bounding artefact: take ψ_{±1} = dipole-type ∇^⊥ψ_j and ω_{∓1} bumps upstream at distance L, normalised in a₁ and b. The product then has W³|v·∇ω| ~ L^{1/2−2σ} [ESTIMATE-level construction, same scaling as mid_k0bud §3].
    - **σ = 1/2: c_F ≤ 1 [PROVED].** The quotient is [(1+t)/(1+r)]^{3/2}/(1+s)². If t ≥ 1, it is < 2^{3/2}/(1+tanh 1)² = 0.912. If t < 1, then (1+t)/(1+r) ≤ 1, so it is ≤ 1. Float sup: 0.7071.
  - Sym: F ≤ (a₀_h b₀_k + a₀_k b₀_h) + c_F(a₁_h b_k + a₁_k b_h). **Coefficient: 1 at σ = 1/2; ∞ at σ = 1/4.**
- **T row.**
  - (0,0): W²|v₀⊗v₀'| ≤ a₀a₀', so sym gives **2**·a₀_h a₀_k. The factor 2 is sharp for h = k: it is the diagonal pair, which appears only once in (Σ)(Σ).
  - (j,−j), j≠0: c_T = sup W²/(Ŵ⁴V²) = sup (1+t)/((1+s)²(1+r)^{1+2σ}). This is ≤ (1+2r)/(1+r)^{3/2} ≤ 3/2^{3/2} = 1.061 at σ = 1/4 (decreasing for r > 1/2), and ≤ 1 at σ = 1/2. Float: 0.354 and 0.25. Wiener: Σ_j x_j y_{−j} ≤ (Σx)(Σy), so sym ≤ 2c_T a₁_h a₁_k.
  - **Coefficient: 2** (it is ≥ 2c_T in both cases).
- **Y0 = max(G, F, T) ≤ max(1, c_F, 2)·‖h‖‖k‖. This is 2 at σ = 1/2 and ∞ at σ = 1/4.**

## 2. The 0×(±1) products, in the k=±1 rows (Y1, Ŵ³V, C^α) [PROVED]
- l=0 flux: Ŵ³V ω₀v_m = (Ŵω₀)(Ŵ²Vv_m).
- j=0 pointwise: Ŵ³V v₀·∇ω_m = (Ŵv₀)(Ŵ²V∇ω_m).
- Ŵ ≤ W, so the sup parts are ≤ e·a₁ and a₀·b.
- Hölder parts: e and a₀ in §0 are sup-only in W. The C^α part must then be carried as follows.
  - (a) RECOMMENDED: add θ_H[Ŵω₀]_α to e and θ_H[Ŵv₀]_α to a₀. Then |ω₀|_{C^α_Ŵ} ≤ e, and the ASM_NORM_RB §4 monomials apply verbatim: e·a₁ and a₀·b with coefficient 1.
  - (b) If W-weighted Hölder parts are used instead: q' = Ŵ/W ≤ 1 and |∇log q'| ≤ |∇log W| + |∇log Ŵ| ≤ 2.5 (r ≥ 1). A path around the cylinder costs π/2, which gives L_{q'} ≤ 3.93. The coefficient becomes 1 + θ_H·3.93.
- The other Y1 monomials are unchanged: a₁·b with coefficient 1 + θ_H L_q, and c·d with coefficient 1.
- L_q = 1.527 (σ = 1/4) and 1.666 (σ = 1/2) (ASM_NORM_RB §4).
- **Y1 ≤ (1 + θ_H max(L_q, [L_{q'}]))·‖h‖‖k‖.**

## 3. Result: Lipschitz constant of the quadratic part [PROVED given §0]
  **L_quad ≤ max(1, c_F, 2) + 1 + θ_H·max(L_q, [L_{q'}])**
- **σ = 1/4 (current R-b choice): L_quad = ∞.** The obstruction is the F row (b₀ output) at the (±1,∓1) pair, a gap of (1+r)^{1/4} upstream. New finding: mid_k0bud §4 checked only the (0,0) monomial.
- **σ = 1/2, option (a):**
  - L_quad ≤ 2 + 1 + 1.666θ_H.
  - θ_H = 1: **4.666**. θ_H = 0.1: **3.167**. θ_H → 0: 3.
- Option (b) adds 3.93θ_H in place of 1.666θ_H. This gives 6.93 at θ_H = 1.
- Cost of σ = 1/2 elsewhere (ASM_NORM_RB §5(ii)): the k≠0 residual weight at r = R rises by (1+R)^{1/2} = 14.2 at R = 200 (against 3.76 at σ = 1/4).
- Alternative fixes, NOT proved:
  - keep σ = 1/4 and strengthen b to Ŵ^{5/2}V·|∇ω_k| (an A-side burden), or
  - route the (j,−j) part of the b₀ output through Hölder flux data (CZ).
- Full Lip = L_quad + (DtN/wall rows ℓ, m: ASM_YNORM, as in ASM_NORM_RB §4) + L_mix. L_ext is linear (background coupling), so it belongs to Z0/‖A‖, not Lip (ASSEMBLY_LOG l.1466).

## 4. §5 NK cap redone: ‖F(x̄)‖_Y < 1/(2B²·Lip) [ESTIMATE: B is a lower bound only]
B_0 is taken from mid_k0bud: the max row constant 6708 (G→b₀), rounded to 7e3. C_Lamb is MISSING, so B ≥ max(7e3, C_Lamb-row). Because B is a LOWER bound on ‖A‖, each cap below is an UPPER bound on the admissible residual, i.e. optimistic.
| case | B | Lip | cap | vs 1e-10 target |
|---|---|---|---|---|
| old §5 (Lip=1 implicit) | 7e3 | 1 | 1.02e-8 | — |
| no cylinder factor, θ_H=1 | 7e3 | 4.666 | **2.19e-9** | passes, 1.3 decades |
| no cylinder factor, θ_H=0.1 | 7e3 | 3.167 | **3.22e-9** | passes, 1.5 decades |
| (1+C_B), C_B=26.59 (R=200), θ_H=1 | 1.931e5 | 4.666 | **2.87e-12** | FAILS by 1.5 decades |
| (1+C_B), C_B=26.59, θ_H=0.1 | 1.931e5 | 3.167 | **4.23e-12** | FAILS by 1.4 decades |
| (1+Ĉ_B), Ĉ_B=34.39 (R=25 smooth cap), θ_H=1 | 2.48e5 | 4.666 | 1.75e-12 | FAILS by 1.8 decades |
| σ = 1/4 (any B) | — | ∞ | 0 | FAILS (structural) |
- θ_H → 0 buys at most a factor 4.666/3 = 1.56, and it costs 1/θ_H in the Schauder part of ‖A‖.
- If the Schauder factor enters B linearly, the cap scales like θ_H²/(2·B²·(3+1.67θ_H)), so small θ_H is WORSE. θ_H ≈ 1 is the right choice unless ‖A‖'s Hölder part is decoupled.
- Verdict:
  - Without the cylinder factor, the budget closes at 1e-10 with 1.3–1.5 decades of margin. This is about 0.7 decade less than mid_k0bud §5 claimed, and conditional on C_Lamb ≤ ~7e3.
  - With (1+C_B) it fails by ~1.5 decades. A residual of ≲ 2.8e-12 would be needed (spectral residual target ~1e-12: plausible for the spectral x̄ [ESTIMATE], but it must be demonstrated by the forward team).
  - At σ = 1/4 nothing closes, whatever B is.

## Status
- PROVED:
  - all monomial bounds of §1–2 (hand; float check of the quotients);
  - c_F = ∞ for σ < 1/2 (weight quotient; the bump construction is ESTIMATE-level);
  - c_F ≤ 1 at σ = 1/2;
  - L_quad formula §3.
- ESTIMATE: every cap in §4, since B is a lower bound from mid_k0bud and C_Lamb is MISSING.
- Inherited caveat: a₀ = sup W|v₀| in the uncapped W is flagged FALSE for the true mean flow in ASM_THEOREM §10.2-R1 (N57V: u₂ → c). If a₀ must move to Ŵ or to weight 1, then the (0,0) G/F/T monomials need re-doing (G: e·a₀ then needs W² ≤ w_e w_a, which is the open R1 blocker). This Lip value is conditional on the mid_k0bud §4 X_0.
- Files: mid_k0lip_LIP.md, mid_k0lip_consts.py.
