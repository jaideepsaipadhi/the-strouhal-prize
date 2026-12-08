# 809 — Route 2, first measurement: how far the edge coupling is from converged-implicit

Schur maps Ψ' (records slaved) on the three most amplified inputs, relative differences ‖ΔΨ'h‖/‖Ψ'h‖
(psimodel.py with INLINE=1 PC=3 = predictor–corrector iterated 3× per step; pcpost.py):
| h | lagged − inline(PC0) | lagged − inline(PC3) | inline(PC0) − inline(PC3) |
|---|---|---|---|
| v₁ | 7.8e-3 | 4.1e-3 | 3.7e-3 |
| v₃ | 8.6e-3 | 5.0e-3 | 3.7e-3 |
| v₅ | 7.9e-3 | 4.1e-3 | 3.8e-3 |

- Making the per-step disc–edge coupling more implicit moves the inline map *halfway toward the lagged map*.
  The lagged closure (waveform relaxation, records converged over the period) is itself an implicit-in-the-limit
  coupling, so this is consistent with both converging to the same implicit discrete operator.
- The remaining spread between formulations is ≈ 4e-3, about 13× above the 3e-4 Z₁ needs (808).
- PC3 is not yet converged (its change from PC0 equals its remaining gap), and the strip drive (drive_jit) is still
  explicit at the start of each step.

Route 2 therefore means: (a) the strip drive and the m = 0 edge solve both evaluated at the new time level, with the
coupling solved to convergence (Newton/fixed point on the interface unknowns per step, or one global space-time
solve over the period, which is what the NK unknown would be anyway); (b) verify that lagged, inline-PC∞ and the
global implicit system agree to ≤ 1e-4 relative on v₁…v₆; (c) then the remaining defect is the CN time truncation,
O(Δt²), of the same class as Y₀. Expected cost: a new coupled step routine (implicit interface solve) plus one
recomputation of the Schur maps (≈ 2–4 h per model on the six inputs).
