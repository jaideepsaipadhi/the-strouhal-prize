# 401 — How small can R₀ be at Re = 50? Group-A loop scan (RUN, IND)

re65/agrp_unified.py at ν = 0.04 (L3 loop = the binding far-wake contraction; it must be < 1):

| R₀ \ D | 1.40 | 1.42 | 1.47 |
|---|---|---|---|
| 100 | FAIL (a(τ₀) = 1.12 ≥ 1) | — | — |
| 150 | 1.78 | 2.17 | 3.89 |
| 160 | 1.11 | 1.23 | — |
| 165 | 0.950 | 1.050 | — |
| 170 | 0.829 | — | 1.167 |
| 180 | 0.654 | — | 0.878 |
| 200 | 0.450 | — | 0.570 |
| 300 | 0.157 | — | 0.181 |

- With the conservative drag interval D ∈ [1.36, 1.47] (inherited from Re 65): **R₀_min ≈ 180** (300 → 180).
- With a certified narrow D around the Re 50 value (the new orbit gives C_D = 1.3969 at 12,10,48,10; take D ≤ 1.41 after enclosure): **R₀_min ≈ 165–170.**
- The loop is very sensitive to D (it scales through e₀ = D/√(4πνR₀)), so **certifying D tightly from the orbit is the main lever.**
- Below ≈ 160 the far-wake expansion (ε₀ = A/√R₀) itself breaks (a(τ₀) ≥ 1 at R₀ = 100). Going lower would need a new far-wake lemma, not constants.
- Owed for R₀ < 200: Z2_par is not tabulated (needs a268/z2fold268.py, absent from the repo; or rebuild). It grows as R₀ drops, which tightens the Y target.
- Payoff: the domain shrinks from 300 to ~170–180 (fewer radial elements, ≈ 20–30 % fewer radial dofs; certification ∝ n), and wake resolution is easier.
