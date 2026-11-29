# 608 — Shooting NK budget (532–534) updated with the closed coupled-model numbers (595–601). The 2% map error costs about 0.17 of Z₁. The budget still closes, by about 4×, on proxies.

The condition is 2·Y₀·b·Z₂ < (1 − Z₁)² (533).

| constant | 533/534 (RO=60 sponge proxy) | now (closed coupled PERX model) | source |
|---|---|---|---|
| Y₀,s | 4e-5 | 4e-5 (orbit unchanged) | 526/527 |
| b_s | ≤ 17 | lower bound 8.2–8.6 on the slow-pair subspace; Krylov σ_min still falling at k=16 | 601, 597 |
| Z₂,s | 22–47 | unchanged (Route C, measured Γ) | 532/533 |
| Z₁ tail + cut | ≈ 0.35 (with ‖A_N‖ = 17) | ≈ 0.02 + b·0.02 | 534 |
| Z₁ model error | — | b·‖M_model − M_true‖ ≈ b·0.02 (phase test 2.2%, 595) | new |

Taking b = 17 as the conservative cap (523/524; 601 is consistent with it but is a lower bound):
- Z₁ ≈ 0.02 + 17·0.02 + 17·0.022 ≈ **0.73**, so (1 − Z₁)² ≈ 0.07,
- 2Y₀bZ₂ ≈ 2·4e-5·17·47 ≈ **0.064**.
- **Marginal.** The margin is gone once the 2% model error is charged at the b = 17 cap.

Taking b ≈ 8.6, the measured slow-pair value:
- Z₁ ≈ 0.02 + 8.6·0.042 ≈ 0.38, so (1 − Z₁)² ≈ 0.38,
- 2Y₀bZ₂ ≈ 0.032.
- **Closes by about 12×.**

## Reading
1. What decides it is the **model error times b**. The phase-test defect (2.2% at NPER=5, 595) has to come down to about 0.5%, or b has to be pinned near 8.6 rather than 17. Either restores a comfortable margin.
2. So the two useful next measurements are:
   - (a) **an upper bound on b_s** for the coupled model. This means deflating the 601 pair exactly (bordered, with its left and right vectors) and running power iterations on the remainder, whose DMD |μ| ≤ 0.84, so it contracts quickly. It costs a few Ψ runs, about 16 min each.
   - (b) **cutting the phase defect.** Its sources are the history truncation (KH=180, mean-free), inner-strip periods (NPER), and the m=0 1D closure. 595 had |dQ| converging (6.8e-4 after 5 sweeps), so more sweeps/NPER may be cheap.
3. The far-wake results of 604/605 bear on how accurate g has to be. They are not in this budget, because g is a constant input whose error goes into Y₀ (419: frozen-Ω mismatch about 3e-3 at R = 100; needs re-checking at R = 48).

## Caveat on Y₀ (corrected)
An earlier version of this section charged 419's g error (2.8e-3) to Y₀. That number was R = 100 with g frozen from another orbit. At R = 48, g48_sec is the self-consistent secant closure against W (520/521), and the interface mismatch is F_A ≈ 4e-5. 527 lists it as Z₁ item (ii). It is already in the 526/527 budget (Y₀ in H¹ ≈ 3.6e-5). **The g error is not the binding item.** What binds is the rigorous versions of b and Z₁ (527 "remaining items").
