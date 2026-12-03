# 720 — W's off-node residual (round-4 dump): the vorticity equations are clean (≤ 1e-5 outside the overlap); the streamfunction (kinematic) equations are not

w_s3 RESID mode (505) on /tmp/cplW176d/w.npz, spectrally interpolated to ND = NDL = 30 (from 20; η grid unchanged, because the inflow data is
NE-sized). WARM set to the same dump (defines the phase origin); NUDGE dropped (it only acts at x < 44, inside the disc). Pointwise max of the
interior-row residuals in W's own (similarity-scaled, demodulated) variables, by x band:

| x band | R1 (φ, mean kinematic) | R2/x² (mean vorticity) | a₁ (k=1 vorticity) | ps₁ (k=1 kinematic) | ps₃ | ps₅ |
|---|---|---|---|---|---|---|
| 48–56 | 3e-8 | 7e-8 | 7e-9 | 1.7e-5 | 7e-6 | 1.3e-6 |
| 64–83 | 8.5e-6 | 6.9e-6 | 9e-7 | 4e-7 | 4.8e-6 | 4.4e-6 |
| 114–156 | 5.6e-5 | 1.3e-5 | 1.8e-6 | 1.5e-5 | 8.3e-5 | 4.4e-5 |
| 156–215 | 9.0e-5 | 1.1e-5 | 2.2e-6 | **1.0e-3** | 1.1e-4 | 4.8e-5 |
| 215–295 | 1.3e-4 | 8.5e-6 | 2.6e-6 | **2.2e-2** | 1.2e-4 | 1.1e-4 |
| 295–559 | 2.5e-4 | 5.9e-6 | 1.4e-6 | **2.5e-2** | 8e-4 | 1.1e-4 |
| 559–2000 | 2.5e-3 | 1.8e-6 | ≤ 1e-8 | **1.1e-1** | 8e-4 | 1e-4 |
(42–48, the overlap/nudging zone inside the disc: ps₁ 2e-4, a_k ≤ 4e-6. Not part of x̄, which uses gal there.)
RESMAX locations: the ps_k and R1 maxima sit at the lateral edge η = ±7.98, the first interior row next to the Neumann lateral data;
a₁–a₃ maxima are at the inflow x = 36.

## Reading
- **Vorticity transport (R2, a_k) is resolved:** ≤ 1.3e-5 everywhere downstream of the disc, falling to ≤ 1e-8 for the street at x > 559.
- **The kinematic (Poisson) rows are not,** in the far field and at the lateral edge: ps₁ grows to 0.1 (demodulated, similarity units) for x ≳ 500.
  That is a mismatch between W's street streamfunction and the vorticity it should be induced by. It is a closure/representation issue at
  η = ±8 (the lateral Neumann data come from a Biot–Savart exterior), not a transport error.

## Consequence for x̄ and Y
Define the exterior velocity of x̄ **from W's vorticity by exact Biot–Savart** (plus the harmonic part), not from W's ψ_k. Then kinematics
holds exactly, and the NS residual of x̄ is the vorticity-equation residual (R2, a_k: ≤ 1.3e-5 pointwise, decaying) plus
(u_BS − u_W)·∇ω̄ + ū·∇... terms. Those are driven by the ps-residual, and they are small only where ∇ω̄ is small, i.e. downstream where the
wake has spread. That has to be converted to the far-field weighted norm of 660–664 and evaluated; the pointwise numbers above are not yet it.
**Status: W's own residual is not yet bounded in the norm that matters.** The pieces in the vorticity equations look fine. The kinematic
mismatch at the lateral edge is the item that could cost. Next: compute u_BS from W's vorticity on the street region, measure ‖u_BS − u_W‖, and
form the induced vorticity residual.
