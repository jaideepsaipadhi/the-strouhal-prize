# 617 — The upstream defect is externally forced (ψ_m ∝ r^m), and part of it was a **half-step lag** in the disc→strip drive. Time-centring the coupling (TC=1) takes the defect from 3.75% to 3.01% (η=0.02 weighted: 6.05% → 4.32%).

## Diagnosis (dslope.py, on the SH=0.125 defect)
- **Radial slope.** For m = 1, 2, 4–8 the defect's ψ_m grows outward with slope ≈ +m over 30<r<47 (m=5: +4.99, m=6: +5.21, m=8: +6.17). The phase mode decays (slope −0.6 to −1.2). So the error is a **harmonic field forced at r = R through the row-A data**, not something radiating from the body.
- **Row-A data error,** |Δ(Rψ_r + |m|ψ)|/|same for φ|: 3–9% for m ≤ 8. It looks larger in ψ (13–35% at r=47) because φ's row-A data measures only its small growing part.
- **Lag signature.** The error fits ed ≈ c·∂ₜq with Re c ≈ −0.06 to −0.07 for all m. That is a lag τ ≈ 0.65 H.

## Cause
In couple_abc.py each strip step over [nH, (n+1)H] froze the disc-side drive at the left endpoint t = nH for both sub-steps. The drive is: the disc vorticity imposed on the overlap cells, the exterior velocity from the disc, and the DECOMP field. That is first-order explicit coupling, an H/2 lag.

## Fix (TC=1)
The sweep already has the whole disc trajectory, with states[n] at (n+1)H. Each sub-step now uses the drive linearly interpolated to its own midpoint, with weights ¼ and ¾ toward (n+1)H. The cost is one extra drive evaluation per step.

## Result (SH=0.25, DIP=−1, NIT=4, NPER=5)
| | G defect | η=0.01 | η=0.02 | η=0.03 | Re(ed/∂ₜq), m=4 | outer share upstream / wake |
|---|---|---|---|---|---|---|
| before (615) | 3.75% | 4.15% | 6.05% | 9.28% | −0.063 | 50% / 44% |
| **TC=1** | **3.01%** | 3.11% | **4.32%** | 6.47% | −0.026 | 39% / 56% |

## What is left
- The residual row-A error is now mainly ≈ −i·m·0.012·q (the imaginary part of ed/q grows ∝ m). It looks like a rotation by about half a θ-cell, but a global rotation of φ explains none of the defect (drot.py: 3.01% → 3.00%). It is therefore confined to the small growing part of the boundary data and is not the bulk.
- The bulk is now in the wake sector (56%). Earlier fixes have given 4.53 → 3.75 (dipole) → 3.01 (TC), and SH=0.125 alone gave about −10%. Combining them, I expect about 2.7%.

## Budget (η=0.02, b ≈ 10.5–15)
- The model term is about 10.5 × 0.043 ≈ 0.45 (0.65 at b = 15). With tail and cut Z₁ ≈ 0.47–0.67, so (1 − Z₁)² ≈ 0.11–0.28, against 2Y₀bZ₂ ≈ 0.04–0.056.
- **It now closes on proxies at b ≈ 10.5 (about 5×) and marginally at b = 15 (about 2×).** Each further halving of the defect roughly doubles the margin.
