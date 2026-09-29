# mid_n53_LEAF — corrected ASM N5.3 leaf text (item mid-n53-rewrite)

Middle team, prefix mid_n53_. This is a DRAFT for the assembly team to paste over ASM_THEOREM.md line 147-150.
ASM_THEOREM.md itself is NOT edited here. Sources: MID_LEMMA1_v2.md (L2 form, ACCEPTED), MID_L1H.md (H^-1 form, ACCEPTED_WITH_CAVEATS).
Only a closed-form evaluation of the formulas below was run (under 1 s). No MORNING_RUNS entry.

## What is removed (and why)
- "resolvent <= 1/(k Om - Y0(1+delta))": no proof gives this. The L2->L2 proof gives the prefactor C_f = 1 + a/(2 sqrt(nu G_s)) (~2.75), not 1 (MID_LEMMA1_v2 §1 Remark).
- "||D^-1||_{H^-1->H^1} <= 1/mu" (ROUTE_B_RESIDUAL line 206): FALSE. ||D^-1||_{H^-1->H^1} >= 1/nu = 25 for every k0, on the exterior and on the truncated/DtN domain (MID_L1H §3, PROVED, referee-verified).
- Neither number may be used as an H^-1 -> H^1 bound anywhere (N5.5, Z0, Schur closure).

## Replacement leaf text

```
├─ N5.3 time tail |k| ≥ k₀: 𝒟 = Q L Q, L = ∂_t + νA + P B(t), B(t)v = (U·∇)v + (v·∇)U   [PROVED as math; constants INDICATIVE]
│     Inputs (orbit sups over t AND x, U = time-dependent orbit, ν = 0.04):
│       a = sup|U|, G = sup|∇U|_op, G_s = sup max(0, −λ_min(sym ∇U)) > 0          [INPUT; MISSING rigorous: tail_]
│       Y₀ = a√(G_s/ν) + G;  m := k₀Ω − Y₀ > 0 required;  k₀ = ⌊Y₀/Ω⌋ + 1
│     Only (O1)-(O2) are used: no ∂_t U, no decay, no smallness. Ω fixed (Ω-column bordered in N5.0).
│   ├─ N5.3-L2  (MID_LEMMA1_v2)  data f ∈ Y_Q = Q L²(0,T; L²_σ), norm ‖f‖ = time-normalized L²_T L²_x
│   │          solution in X_Q = Q[H¹_per(L²_σ) ∩ L²(D(A))]
│   │     (i)   ‖v‖      ≤ (C_f/m) ‖f‖,           C_f = 1 + a/(2√(νG_s))
│   │     (ii)  ‖∇v‖     ≤ √(G_s/ν)‖v‖ + ‖f‖/(2√(νG_s))
│   │     (iii) ‖∂_t v‖  ≤ ‖f‖ + a‖∇v‖ + G‖v‖
│   │     (iv)  ν‖Av‖    ≤ ‖f‖ + ‖∂_t v‖ + a‖∇v‖ + G‖v‖
│   │     Use when the coupling 𝒞 = Q DF P is bounded into L² (needs Bernstein/√N_fin factor).
│   ├─ N5.3-H⁻¹ (MID_L1H)  data norm ‖f‖₋₁ = ‖A^{-1/2} P f‖_{L²_T} (HOMOGENEOUS H⁻¹, dual of ‖∇·‖ on H¹₀∩L²_σ)
│   │          solution in W_Q = Q{v ∈ L²(V): ∂_t v ∈ L²(V')}, no D(A) regularity
│   │          b = √(G_s/ν) + a/ν
│   │     (i)   ‖v‖       ≤ C_s ‖f‖₋₁,   C_s = (b + √(b² + 4m/ν))/(2m)
│   │     (ii)  ‖∇v‖      ≤ K_∇ ‖f‖₋₁,   K_∇ = 1/ν + √(G_s/ν) C_s      (sharp order: ≥ 1/ν always)
│   │     (iii) ‖∂_t v‖₋₁ ≤ (1 + νK_∇ + 2aC_s) ‖f‖₋₁
│   │     Use when 𝒞 is measured in divergence form (‖div(F)‖₋₁ ≤ ‖F‖_{L²}; ‖Bv‖₋₁ ≤ 2a‖v‖).
│   │     Non-divergence couplings (pressure/BC traces, DtN rows) need their own ‖·‖₋₁ bound.   [MISSING]
│   └─ Choice between the two is made in N5.5 by comparing PRODUCTS ‖𝒟⁻¹‖·‖𝒞‖ in matching
│         norms, never the ‖𝒟⁻¹‖ alone (the data norms differ).
│     Domain: proved on the exterior D = {|x|>1}; truncated/DtN transfer T1-T3 [PLAUSIBLE] (MID_DTN_TRANSFER).
│     Fix(S): holds verbatim on the symmetric subspace.
```

## Indicative table (one consistent input set)
Inputs as MID_LEMMA1_v2 §6: ν = 0.04, a = 1.18, G = 3.2, G_s = 2.83, Ω = 0.3825 (NOT orbit sups).
Then √(G_s/ν) = 8.411, Y₀ = 13.125, C_f = 2.754, Y₀/Ω = 34.31, so k₀ ≥ 35.
L2 columns bound per unit ‖f‖; H^-1 columns per unit ‖f‖₋₁.

| k₀ | m | (i) C_f/m | (ii) ‖∇v‖ | (iii) ‖∂_t v‖ | (iv) ‖Av‖ | C_s | K_∇ | (iii)-H⁻¹ |
|---|---|---|---|---|---|---|---|---|
| 35 | 0.262 | 10.50 | 89.8 | 140.6 | 7031 | 145.3 | 1247 | 393.7 |
| 36 | 0.645 | 4.27 | 37.4 | 58.8 | 2941 | 59.5 | 525 | 162.3 |
| 38 | 1.410 | 1.95 | 17.9 | 28.4 | 1420 | 27.5 | 257 | 76.3 |
| 40 | 2.175 | 1.27 | 12.1 | 19.4 | 969 | 18.1 | 177 | 50.7 |
| 45 | 4.087 | 0.67 | 7.2 | 11.6 | 580 | 9.9 | 108 | 28.7 |

Note: MID_L1H §4 and the referee re-check (C_s = 39.4, K_∇ = 344 at k₀ = 36) used Y₀ = 12.8, which is the old
mixed-ν value. At the consistent ν = 0.04 input set, C_s = 59.5 and K_∇ = 525 at k₀ = 36. The formulas are unchanged.
All numbers are INDICATIVE.

## What remains
1. Rigorous orbit sups a, G, G_s for the time-dependent U at ν = 0.04 (tail_/forward). Then k₀ and the whole table follow in closed form.
2. N5.5 must pick L2 or H^-1 by the product ‖𝒟⁻¹‖‖𝒞‖. The H^-1 route needs ‖·‖₋₁ bounds for the non-divergence rows.
3. T1-T3 truncated/DtN transfer is still PLAUSIBLE.
