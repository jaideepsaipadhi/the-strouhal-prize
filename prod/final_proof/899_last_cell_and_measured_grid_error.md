# 899 — The last-cell error was a data bug; grid error measured directly; grid g5

Floating point. ℓ¹ norm of 897 throughout.

## 1. What the last-cell error was
898 proposed splitting the last cell. The residual there sat at |y| ≈ 6–9 (69 % of the k = 0 part at r = 46.3), off the wake core. Cause: `couple.py` multiplied the vorticity trace by the cutoff meant for blending ψ, which starts at η = 4.5, where the vorticity is still about 1e-2. Row B therefore received inconsistent data.
Fix: a separate cutoff for the vorticity, η = 7 to 7.95 (`OMCHI`). Effect: g_B changes by 3.6e-4 (about 10 %), the orbit moves by **8.4e-5**, and the |y| = 6–9 share drops to 1 %. Rounds 1–5 of 898 converged to a slightly wrong closure because of this.
Inner and outer vorticity agree to 1e-6 to 5e-6 on r = 45–48.
What remained was high-frequency ripple away from the wake, outside the reduced angular basis.

## 2. Grid g5
Cells: last two of width 1 (`G8:2:44:1`); M = 272; wake functions (16,72,1.2) inside r = 24 and (16,96,1.2) outside; K = 10 for now.

| | g4 | g5 |
|---|---|---|
| residual ‖F‖ | 1.66e-6 | **8.0e-7** |
| last cells (r > 46) | 1.35e-6 | 3.6e-7 |
| wall cells | 6.0e-7 | 6.0e-7 |

## 3. Y_grid measured, not scaled
Distance g4 → g5 at fixed closure data and K = 10: **2.34e-4** (scaled estimate in 898: 1.9e-4).

A one-cycle shortcut (`fine3.py`, `fine4.py`) gave 1.7e-3. It is **not valid here**: the fine step has viscosity only, and for the last cell it left a residual 9× larger than the one it started from. Its result for the wall part is usable, because there the residual drops 60×: wall error 6.0e-7 → **1.9e-5** in the flow.

Estimate for g5: wall 1.9e-5, plus the outer part scaled by residual (2.15e-4 × 5.3/15.5 ≈ 7e-5), **≈ 9e-5**. Not measured; that needs a grid g6.

## 4. Coupling on g5
One round with the corrected data, damped by 0.7: mismatch 1.2e-4 (g_A) and 4.2e-5 (g_B) in gain units, orbit step 2.31e-4. With the loop gains seen in 898 (−0.73 to 0) the remaining mismatch is between about 1e-5 and 1e-4. **One more round is needed to pin it down.**
Ω = 0.383158893.

## 5. Budget
| | |
|---|---|
| Y_grid(g5), estimated | 9e-5 |
| Y_join, range | 1e-5 to 1e-4 |
| **total** | **1.0e-4 to 1.9e-4** |
| allowed (897, conservative / measured second mode) | 2.7e-4 / 4.0e-4 |

Harmonics 11–16 are missing from the g5 orbit and must be restored before use. W's own discretisation error is not included.

## Next
1. One more coupling round on g5, then K = 16.
2. Γ in the linearisation; the two modes, Z₀ and ‖𝒜‖ on g5.
3. W's discretisation error in this norm.
