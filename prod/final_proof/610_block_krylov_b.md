# 610 — Block Krylov (3 smooth starts × 3): 1/σ_min(I−Ψ) = 3.35, 5.19, 7.93 at k = 3, 6, 9. Smooth starts beat single-vector Krylov by about 2×. At k=9 it reaches the 601 slow-pair value (≈8.2–8.6) but has not levelled off.

## Setup (blk.py)
- Starts: the phase mode at t = T/4 and T/2 (each phase-projected) and Ψ³x from 601. All three are smooth physical fields.
- Block Arnoldi in the G (velocity) inner product, with the phase mode projected out after every application.
- Measured quantity: σ_min of Ĩ − H̃.
- NIT=4, NPER=5, about 14 min per Ψ.

| block | k | σ_min | 1/σ | trailing σ | Ritz values nearest 1 |
|---|---|---|---|---|---|
| 1 | 3 | 0.299 | 3.35 | 1.02, 0.70, 0.30 | 0.907, 0.590 |
| 2 | 6 | 0.193 | 5.19 | 0.85, 0.46, 0.19 | 0.913, 0.398±0.05i |
| 3 | 9 | **0.126** | **7.93** | 0.77, 0.38, 0.13 | 0.756±0.084i, 0.442±0.32i |

## Reading
- **Comparison with single-vector Krylov.** Single-vector Krylov (597) needed k=16 to reach 1/σ = 3.54. The smooth block reaches 7.93 at k=9, so it is far more efficient at finding the slow subspace.
- **Agreement with 601.** At k=9 the bound matches 601's ‖(I−Ψ)⁻¹‖ ≈ 8.2–8.6 on the slow pair. The two methods use different starts and different machinery, so this is independent agreement on b ≈ 8 as a lower bound.
- **Not converged.** σ_min fell by a factor of about 1.5 per block. The slowest Ritz values are still moving (0.91 → 0.76±0.08i), as for the nilpotent-like slow space of 598/609.
- **Extrapolation.** If the decrease continues geometrically at ≈1.5× per block but slows, as Krylov does once the space is captured, a limit of b ≈ 10–15 is plausible. That is consistent with 523's ≤ 17.

## Budget implication (608)
At b = 8 the shooting NK closes by about 12× on proxies. At b = 15 the margin is about 2×, with the 2% model error charged. The phase-defect reduction (608 item (b)) is therefore worth doing in parallel. It is the cheaper lever, since b enters Z₁ linearly through the model error.

## Next
- Another 1–2 blocks (about 45 min each) to see σ_min level off.
- In parallel, mathematically: a model of the slow space as a shift-with-gain operator (598), now with an injection term from the near body (601's DMD pair as the source), to predict the limiting σ_min analytically from N≈4, g, μ_pair.
