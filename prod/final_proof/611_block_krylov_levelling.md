# 611 — Block Krylov k=12, 15: 1/σ_min = 8.32, 8.95. It is levelling off (7.93 → 8.32 → 8.95 against 3.35 → 5.19 → 7.93 earlier). b ≈ 9–11 is the likely limit on the closed coupled model.

| k | 3 | 6 | 9 | 12 | 15 |
|---|---|---|---|---|---|
| 1/σ_min(I−Ψ), G norm, phase projected | 3.35 | 5.19 | 7.93 | 8.32 | 8.95 |
| increase per block | — | ×1.55 | ×1.53 | ×1.05 | ×1.08 |

- The growth rate fell from ×1.5 to ×1.05–1.08 per block. The Krylov space now contains the slow subspace.
- If the remaining increments decay geometrically, the limit is about 9.5–10.5. With a safety factor for slow directions the starts do not see, **b ≈ 9–11**.
- The slowest Ritz values are still wandering (0.948±0.16i at k=12, 0.784±0.22i at k=15). This is the non-normal, shift-like structure of 598/609, and for b only σ_min matters.
- This is independent of the 601 DMD estimate (8.2–8.6) and of 523 (≤ 17), and consistent with both.

## Budget (608, shooting form, proxies)
At b = 10:
- Z₁ ≈ 0.02 + 10·(0.02 tail + 0.022 model) ≈ 0.44, so (1 − Z₁)² ≈ 0.31;
- 2Y₀bZ₂ = 2·4e-5·10·47 ≈ 0.038;
- **margin about 8×.** It is still on proxies. The model-error term (0.22) is now the largest Z₁ item, so cutting the phase defect from 2.2% is the best lever.

## Status
b is now measured (within about 20%), not just bounded below. What remains for a rigorous b is the bordered inverse on the Krylov space plus a contracting-complement bound (Lemma 598 with ε from 609's remainder decay). That needs the slow block's complement to contract faster than 0.9 per period. A 15-vector deflation gives a much smaller complement than 609's 2D one, so ε should be re-measured on it.
