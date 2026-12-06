# 779 — One-step splitting check with exact boundary data: M0BLK costs ×6 in m = 0; m = 1 is already off without it

`scripts/a412/splitchk.py`: start from ẏ(0) (unconstrained fits), give the disc the exact phase-mode boundary data
(m = 0 pivot ψ₀(R, t) from ẏ, row-A affine q_m(t) = y_p − s·y from ẏ), step 4 times (t = 0.4), and compare disc
vorticity on r < 44 with ẏ(0.4) per m. 'm0blk' additionally overwrites m = 0 after each step by ψ₀ = −∫u dr from
the 1-D swirl solver (forcing from the model state, exact u_R).

| | m=0 | m=1 | m=2 | m=3 | m=4 |
|---|---|---|---|---|---|
| plain disc, exact data | 1.6e-3 | **1.49e-2** | 2.7e-3 | 1.9e-3 | 8.7e-4 |
| + M0BLK overwrite | **1.0e-2** | 1.72e-2 | 3.1e-3 | 2.1e-3 | 9.7e-4 |

Readings.
1. The overwrite multiplies the m = 0 error by ≈ 6 over 4 steps, even with exact edge data, and passes ≈ 15 % more
   error into m = 1. That is the splitting error 778 suspected. The 1-D solver is exact when its forcing is exact
   (776), but here its forcing comes from the model state, whose m = 1 is already 1.5 % off. Feeding it back
   through the overwrite discards the disc's own (better) m = 0 response.
2. Independently, the plain disc with exact data drifts **1.5 % in m = 1 in 0.4 time units**, against ≤ 0.3 % for
   every other m. This is 576's "2.7 % floor" (attributed in 578 to radial resolution), and it sits in m = 1,
   the mode carrying the potential-flow/Kelvin coupling. Over a period it mostly does not accumulate: 766 measured
   3.6 % for the whole Picard-closed map. But the m = 0 channel is hypersensitive to it, so this is the ultimate
   floor on how close any m = 0 closure can bring the phase multiplier to 1.

Where this leaves the m = 0 closure:
- A forced 1-D model is only as good as the forcing it is fed. Fed by the model, the overwrite is worse than the
  disc's own m = 0.
- The best variant remains the forced-pivot inline closure (767: phase 0.9956, spurious pair 1.22).
- The unresolved items are both structural:
  (a) the m = 1 floor of the disc itself (radial resolution at r ≈ 1, per 578);
  (b) the m = 0 edge closure, which needs Kelvin to ~1e-3 and currently has ≈ 2 %.
  Neither is fixed by rewiring the coupling.

Next: quantify (a) directly. Repeat this exact-data test on the refined orbit/basis R48M176f, whose radial
resolution near the body is finer: 9 geometric elements on [1, 8]. If the m = 1 drift drops by the refinement
factor, the floor is resolution, and the refined export is the operator to build the coupled map on.
