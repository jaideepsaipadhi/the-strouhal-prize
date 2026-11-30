# 653 — Base-flow sensitivity of the wake-linearized closure, k=2,3; what bounding the base error involves

dbase.py, cut at x = 48, max|ΔU_b| = 0.039 (W48_1 vs similarity):
| k | ‖Δmap‖ | free map | relative | per unit ΔU |
|---|---|---|---|---|
| 1 | 0.0256 | 1.295 | 2.0% | 0.51 |
| 2 | 0.0365 | 1.199 | 3.0% | 0.78 |
| 3 | 0.0453 | 1.117 | 4.1% | 1.04 |
Roughly linear in k, as expected (phase sensitivity ∝ kΩ). At ΔU ≤ 5e-3 these are 0.26/0.39/0.52%.

## What "true mean vs W48 mean" actually is
W48_1 covers x ∈ [36, ∞) (mapped coordinate), overlapping the disc (r ≤ 48) on x ∈ [36, 48]. The interface
mismatch F_A ≈ 4e-5 (527) is the secant-closure residual between W and the orbit at r = 48. Beyond r = 48, W48 is
the only model of the mean. Its error against the true exterior mean has two parts:
1. W solver discretization residual (its own equation, mapped grid) — measurable a-posteriori;
2. model truncation: the mean is forced by the street's Reynolds stress carried by harmonics a1..a6 (6 kept);
   the error is the dropped harmonics' stress, ~|a7|², tiny given the ~geometric harmonic decay.
Neither has been turned into a field-wide bound yet. Both are a-posteriori residual estimates for a 1D-marching
(parabolic in x) solver, so a residual → error bound comes from the same transit/energy machinery (Lemma O).
