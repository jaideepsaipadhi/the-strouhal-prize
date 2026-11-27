# 560 — Domain-adaptive small discs fail: a near-body response converges in RO only algebraically (∝ RO^{−0.6}). The wake's source term couples back from far away. Lemma T (559) is incomplete.

## Test
Smooth near-body initial data (integ5 INIT = smooth, supported r < 7), BCR = ext (exact potential DtN), H = 0.1, M3K3, MM = 160, one half period.
‖u(T/2)‖_{L²}:

| RO | 24 | 30 | 36 | 42 | 48 |
|---|---|---|---|---|---|
| ‖u‖ | 7.7586 | 7.7384 | 7.7245 | 7.7141 | 7.7060 |
| Δ to the next RO | 0.0202 | 0.0139 | 0.0104 | 0.0081 | |
| wall time (s) | 7.6 | | | | 25 |

- The successive differences scale like RO^{−1.6} (local exponents 1.67, 1.58, 1.60). So ‖u‖(RO) − ‖u‖(∞) ∝ RO^{−0.6}, and the truncation error at
  RO = 48 is **≈ 0.0081·48/(6·0.6) ≈ 0.1, i.e. ≈ 1.4% relative.**
- Running near-body columns on small adaptive discs (3.3× cheaper at RO = 24) would carry a ≈ 3% error. **Not usable.**

## Why Lemma T (559) missed it
559 argued: with DtN the disc is exact as long as the perturbation's vorticity stays inside. But the vorticity equation has the source
−u·∇Ω. The perturbation's **induced (potential) velocity**, which reaches everywhere, acts on the base vorticity gradient of the wake at r > RO
and **creates new perturbation vorticity there**. That vorticity is absent from the truncated run, and its Biot–Savart field feeds back.
- The coupling decays only algebraically: induced velocity ~ dipole 1/d² times the wake extent and ∇Ω, integrated along the wake.
- The rate RO^{−0.6} is consistent with an Oseen-wake-weighted 1/d² kernel.

540 Lemma (a) covers only the *passive* region (∇Ω ≈ 0). The wake is not passive, which is why 540 put it in the band. **But a near-body column's
response depends on the wake dynamics at O(1e-2), so the near-body columns are not decoupled from the wake.**

## Consequences
1. **Every column, near-body included, must be run with the coupled gal + W linear operator** out to where the wake source has decayed: 558's
   x ≈ 500 for the k ≠ 0 content, and the A2 region beyond. A disc run (any RO ≤ 48) has an O(1%) operator error for every column. That exceeds
   the Z₁ budget (‖A‖·error ≲ 0.1–0.2 with ‖A‖ ≈ 17 → error ≲ 1e-2, marginal at best).
   - 552 already required this for wake columns. **It is now required for all of them.**
2. **The W linear stepper is the critical-path build.** It must carry the perturbation vorticity generated in the wake strip, coupled
   back to the disc through the same interface data as the nonlinear gal/W coupling.
3. **No further domain crushing** for the near-body runs. Their per-column cost is set by the coupled gal + W linear step.

## What survives of the cost picture
Band ≈ 2–4e3 columns × half period × (cost of the gal + W linear step). gal disc alone: ≈ 25 s per half period (MM = 256, H = 0.1, M3K3). W
linear-step cost: unknown until it is built (W's nonlinear passes took 15–30 min for the Newton solve, not a per-time-step figure).
