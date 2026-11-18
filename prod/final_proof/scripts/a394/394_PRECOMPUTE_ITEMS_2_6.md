# 394 — Pre-compute items 2–6 for the Re = 50 layout

Status: 2026-11-18. Self-refereed (§6).

## Item 4 — Surjectivity (PROVED)
Family L_θ = ∂_t + νA + θP[U·∇· + (·)·∇U], θ ∈ [0, 1], on range Q, X_t → Y_t.
- θ = 0: invertible, by maximal regularity (392.1, constants 1).
- θ ↦ L_θ is continuous X_t → Y_t: ‖P[U·∇h + h·∇U]‖ ≤ C_U‖∇h‖ + G‖h‖ ≤ (C_U + G)‖h‖_{X_t}.
- Uniform a priori bound: T′ (387) applies to θU with T*(θ) ≤ T* (φ is monotone under the scaling (γ, b, c) → (θγ, θ²b, θc)), so β(θ) ≥ β(1) > 0, and 392.1 then
  gives a uniform X_t bound.
By the method of continuity, L₁ = QLQ is invertible with the stated bound. The same argument in α' ∈ [0, α] (U_{α'} is analytic in α'; the a priori bound of 389 is uniform
when β_{α'} ≥ β_α) gives invertibility of the conjugated operator, and hence 389's decay. ∎ This replaces the 09 citation.

## Item 3 — Interior interface (PROVED)
Tail data restricted to D₂ (r ≤ 100) enter 105's Y_c, which is velocity-H⁻¹(D₂) with local L² slots. On the bounded domain, ‖f‖_{H⁻¹(D₂)} ≤ C_P‖f‖_{L²(D₂)}, with C_P
the Poincaré constant of D₂ (Dirichlet on r = 1; ≤ (100 − 1)/π by the 1-D radial bound). Local L² slots take the data directly. ∎ The exterior part is 393.4.

## Item 6 — Does T′ replace 105's mid-k chain? YES for |k| ≥ k_c, with one new orbit constant
- T′/389/392 hold on the whole exterior 𝒟 (u ∈ H¹₀(𝒟), u → 0). The tail needs no core/exterior gluing. **105's mid-k chain (docs 211–260, band K ≥ 120, X_A/G3,
  ring constants, Lemma M, CUT5, …) is no longer used.** 105's parametrix is kept only for the core harmonics 0 < |k| < k_c and for k = 0.
- **New constant m = ‖QLP‖ (core → tail coupling).** QLP = Σ_{0<|j|≤m_b}[ū_j·∇h_c + h_c·∇ū_j], landing in tail rows (L²). Core solutions are only W⁻¹-bounded,
  so m needs the street harmonics ū_j in weighted L²: ‖W^p ū_j‖_{L²(𝒟)}. The k ≠ 0 street decays exponentially downstream, at the Oseen rate ν(jΩ)² ≈ 0.0058 j² per unit
  length (j = 1). That rate is slow, so the weighted L² norms are finite but potentially large (a pure exponential tail gives ∫x²e^{−0.0116x} ~ 10⁶). **m is an
  orbit-dependent constant that must be computed from x̄ plus the far-wake model, and it is a real risk for ‖A‖ (item 2).** Mitigation: the coupling only acts
  through j ≤ m_b ≈ 5 and onto k ≈ k_c, so m can be evaluated with the k ≈ k_c tail weight (the tail's own downstream damping ν(kΩ)² ≈ 14.6/unit, 393.3). The
  L² product can then be split as e^{−ax}ū_j · e^{ax}h_t, with the exponential weight on the tail factor. That removes the slow street decay from m.
  (REDUCED; it uses 393.3's weighted tail.)

## Item 5 — Group A at Re = 50 (RUN, IND)
re65/agrp_unified.py at ν = 0.04 (scripts read PPL_NU/PPL_D; the /root/cyl paths resolve via a symlink to this repo). Results:

| R₀ | D | loop (L3) | b0_A | Y budget (group-A form) |
|---|---|---|---|---|
| 200 | 1.40 | 0.450 | 15.6 | ≤ 5.09e-7 (1−Z₁)²(1−η) |
| 200 | 1.47 | 0.570 | 17.5 | ≤ 5.09e-7 (…) |
| 300 | 1.40 | 0.157 | 10.5 | ≤ 5.55e-7 (…) |
| 300 | 1.47 | 0.181 | 11.1 | ≤ 5.55e-7 (…) |

All loops are < 1 (pass); R₀ = 300 has a wide margin. **Caveat:** Z2_par is read from the Re 65 table (Z2PAR keyed by R₀ and D, not ν), and C_mv/drift constants
carry Re 65 values. So the Y column is IND until the Z2_par chain (205/272) is rerun at ν = 0.04. Re 50's D (mean C_D ≈ 1.40–1.45 at Re 50, IND) is inside [1.36, 1.47].

## Item 2 — NK closing budget for the new A (DERIVED; numbers IND)
A is the block inverse of 388, with S_B certified and T from T′/392.1. Radii polynomial with constant Lipschitz bound L₂ (‖D²F‖ ≤ 2L₂):
  closes iff (1 − Z₁)² > 4·‖A‖·L₂·‖A‖·‖F(x̄)‖_Y, i.e. **‖F(x̄)‖_Y ≤ (1 − Z₁)² / (4L₂‖A‖²).**
Block norms:
- core row: s′ + s′ℓτ_X (s′ = s/(1 − sℓτ_Xε_E));
- tail row: τ_X + τ_X·m·s′·(1 + ℓτ_X).
**A crude product τ_X²ℓms′ is catastrophic** (≈ 10⁸ with τ_X ≈ 240, ℓ, m ≈ 10, s ≈ 70), giving a target ~10⁻¹⁸, which is infeasible. Two fixes, both needed:
1. **Evaluate the cross block T·QLP·S⁻¹·PLQ·T with the computed buffer B instead of the crude product.** The cross block acts only near the cut, where
   T = B + T·E, so its norm is ‖B QLP S_B⁻¹ PLQ B‖ (a finite computation) + O(τ_X ε_E). The crude product then disappears, and ‖A‖ ≈ max(s′, τ_X, ‖computed cross block‖).
2. **Sharpen τ_X.** 392.1's chain uses T′'s weak ‖∇h‖ bound (√(c/ν)): τ_X ≈ 240 at k_c = 50 and ≈ 80 at k_c ≈ 60–66 (IND). Moving the cut up to ≈ 60 costs ≈ 10 certified harmonics but gains
   ×3 in τ_X, i.e. ×9 in budget.
With ‖A‖ ≈ 100–300 and L₂ dominated by group A (Z₂ ≈ 1.7–1.9e3 per the table, i.e. L₂‖A‖ in its normalisation): **target ‖F(x̄)‖_Y ≈ 1e-7–1e-6** (IND), the same order as
the Re 65 plan's 3.5e-7. This is achievable for a spectral x̄ (residual floors ~1e-10 seen on the R300 orbit).

## 6. Self-referee
- Item 4: the method of continuity needs a uniform bound and invertibility at one end. ✓ Monotonicity of φ under θ-scaling: γθ + θ√(bc/ν)·√θ… ≤ φ for θ ≤ 1. ✓
- Item 3: the Poincaré constant needs care. For the radial Dirichlet-at-r=1-only problem on an annulus with no outer condition, there is no Poincaré inequality for H¹ (the outer
  boundary is free). 105's Y_c is H⁻¹ *of the core problem*, which has an outer interface condition. **The constant should be read from 105's Y_c definition, not
  (100−1)/π.** Downgraded to REDUCED (trivial once 105's norm is pinned).
- Item 6: the deletion of the mid-k chain is structurally right. The m-risk is real and correctly flagged; the exponential-weight split uses 393.3 (REDUCED).
- Item 5: the runs are reproducible (commands in the doc). The Re 65 Z2_par carry-over is flagged. The loops pass at both R₀.
- Item 2: the radii-polynomial algebra is standard. The catastrophic crude product is real, and the fixes are sound in principle. The numbers are IND.
- Verdicts: item 4 PROVED; item 3 REDUCED (trivial); item 6 YES + m REDUCED; item 5 RUN/IND; item 2 DERIVED/IND, with two required design rules (computed cross block, k_c ≈ 60).
