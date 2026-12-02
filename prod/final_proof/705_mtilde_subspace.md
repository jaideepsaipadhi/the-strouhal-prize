# 705 — First look at m̃: the numerical propagator amplifies by ≤ 7.4 on a 24-dim subspace (peak at t ≈ 0.9), then ~1.3–1.6 for the rest of the period

mtilde.py: disc only (zero tables), production SDC. 24 starts: the smooth phase mode plus 23 random vectors with coefficients
weighted e^{−m/12}e^{−i/60}. Energy Gram matrices from disc_norms by polarisation. Max generalized eigenvalue gives
the largest amplification ‖Ũ(r,0)x‖_E/‖x‖_E over the span.

| t | 0.1 | 0.9 | 1.7 | 2.5 | 4.1 | 8 | 12 | 16.4 |
|---|---|---|---|---|---|---|---|---|
| max amplification | 2.9 | **7.4** | 2.5 | 1.7 | 1.6 | ~1.5 | ~1.3 | 1.27 |

Caveats:
- This is a **lower** bound on sup‖Ũ(r,0)‖: the subspace may miss the worst (near-wall, Orr-type) directions.
- t = 0.1 includes the projection of x onto the constraint rows (fill/pivots) by the first step.
- One start time (s = 0) only.

Consequence for the bootstrap of 704, if m̃ ~ 10: T·η_op·m̃ ≈ 16·1e-5·10 ≈ 2e-3, and **M_T ≤ ~1.002·m̃·e^{1.05Δs}**.
With K = 8 start times, Δs = 2 gives the factor e^{2.1} ≈ 8, so M_T ≲ 1e2. That is consistent with the M_T·T·‖g‖_V ≈ 2e-2 budget.
The full value comes for free from the dense columns: they are exactly the dense forward runs the bootstrap needs. m̃ at
s = 0 is read off the stored trajectories, and the other starts cost K/2 extra periods per column. Shorter gaps
reduce e^{1.05Δs}. Δs = 2 with K = 8 looks like the right trade-off.
