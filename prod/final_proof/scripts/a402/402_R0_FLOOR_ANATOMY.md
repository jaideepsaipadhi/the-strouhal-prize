# 402 — Anatomy of the R₀ floor at Re = 50 (where a sharper lemma could act)

Status: 2026-11-18. Diagnostic runs (agrp_unified.py, ν = 0.04, D = 1.40). IND.

The first-level contraction is a(τ₀) = a_g(ε₀) + D_a(R₀^{−1/2}) + d₂, with ε₀ = D/√(4πνR₀) (= 0.197 at R₀ = 100).
- a_g = ε[(C_L + ε·lk/(1−εT))/(1−εC_L) + Z/(g(1−εT))], constants C_L = 1.352, lk = 1.363, T = 1.675, Z = 1.000, g = 0.945 (Hermite/OU, nearly sharp **as norms**).
  At R₀ = 100: a_g = 0.785.
- D_a = R₀^{−1/2}(F₀/(1−pF₀) + (F₀+F₁)/g + B₀·c_d), using **stand-in interior trace rows F₀ = .382, F₁ = .425, B₀ = 1.334 from the Re 65 R = 100 orbit**.
  At R₀ = 100: D_a = 0.319 (the B₀·c_d term dominates).

Scan of the binding loop (L3) against the trace rows (scale factor on F₀, F₁, F₀ᵗ, B₀):

| rows | R₀ = 80 | 100 | 120 | 150 |
|---|---|---|---|---|
| ×1 (Re 65 stand-in) | — | FAIL | 274 | 1.78 |
| ×0.5 | — | — | 2.50 | **0.76** |
| ×0.3 | — | — | 1.56 | **0.63** |
| ×0 (ideal) | 275 (a₀ 0.97) | 2.53 (a₀ 0.80) | 1.04 (a₀ 0.69) | — |

Conclusions:
1. **Data lever (no new math):** the rows are traces of the interior orbit at r = R₀. Re 50's street is ≈ 0.4× Re 65's (386; confirmed by the new orbit's harmonic decay), so
   the true Re 50 rows are plausibly ×0.4–0.6, which gives **R₀ ≈ 145–150**. To be measured with a232/trace232.py on a Re 50 orbit that reaches past R₀.
2. **Intrinsic floor of the present far-wake chain:** even with zero rows, the loop needs R₀ ≳ 125 (ε₀ terms). **That is where a sharper lemma must act.**
3. **Candidate sharper lemma: numerical range instead of operator norm.** a_g bounds the ε-perturbation of the OU generator by ‖·‖ of each piece (C_L, Z, T). The
   energy/Grönwall argument only needs the **symmetric part** in the weighted Hermite space, i.e. sup Re⟨M f, f⟩_w / ‖f‖². The antisymmetric (transport) parts of
   the Oseenlet-wake perturbation cancel in the energy. If the symmetric part of the combined ε-operator is ~½ of the norm sum (typical for advective
   perturbations), a_g halves, and the zero-row floor moves from ≈ 125 to ≈ 60–80. **Needs:** rebuilding the combined operator in the Hermite basis (the
   pieces exist in agrp_phi.py / agrp_CL.py / agrp_T_rigorous.py) and an arb eigenvalue bound of its symmetric part with a tail estimate. Not done.
4. Below R₀ ≈ 100 the exterior Oseen parts of the proof (EXT-XBAR residual, 105 exterior) also tighten. Diminishing returns.
