# 778 — The ≈ 1.25 phase multiplier under M0BLK tracks the edge-datum error, not its timing

1. Synchronising inventory and flux (SYNC=1: refresh the overlap injection from the post-step disc and recompute
   GK[n+1] after the step, with the edge solver using an extrapolated GK). Kelvin error along the phase mode:
   2.15 %, 2.07 % for periods 1–2, identical to unsynchronised to 3 digits. So the overlap injection z[inI] is not
   where the timing mismatch sits. 777's lag is empirical: `lost` lagged by one step fits better, plausibly because
   the strip is driven by the disc velocities u_e, v_e frozen at nH across both RK4 substeps, so the strip's
   outflow runs half a step ahead of a time-centred flux.
2. The initial-circulation offset is negligible: g0 vs exact Γ(R, 0) differ by 0.2 % of amplitude, and the mean
   offset after the lag fix is 1.5e-3 against an amplitude of 0.87. Lag + offset: 1.72 % → 1.70 %.
3. The phase multiplier under M0BLK (power growth, `powgrow.py`):

| variant | per-period ratios, settled | reading |
|---|---|---|
| M0BLK (776) | 1.39 1.41 1.37 1.26 1.25 | ≈ 1.25, real |
| M0BLK + LOSTLAG (Kelvin 2.3 % → 1.7 %) | 1.61 1.86 … (k = 9, 10), same sequence as above to 2 digits | unchanged |
| M0BLK + Kelvin cut (u_R ≡ 0, 100 % edge error) | 2.76 2.70 1.73 … | larger, oscillatory |

Reading. Removing a third of the Kelvin error doesn't move the mode, while removing all edge information makes it
worse. So the displacement depends on the edge-datum error, but not linearly at the 2 % level. Either the effective
error the mode sees is not the 2 % measured on ẏ (the mode is not exactly ẏ: cos 0.39), or a second inconsistency
dominates under M0BLK. The obvious candidate is the overwrite itself. Replacing the disc's m = 0 block after each
step discards the disc's own m = 0 response within the step, and the explicit m = 0 → m ≠ 0 coupling has already
used the overwritten values during that step. That is a one-step splitting error in the most sensitive channel.

Status. The m = 0 closure work (767–778) established:
- the lagged E was a relaxation sweep (767);
- the 1.2–1.7 complex pair is the double-forced m = 0 path (769);
- the slope pivot is broken in this assembly (772–775);
- the 1-D swirl model is exact given the edge datum (776);
- Kelvin is 2.3 % off in quadrature, about 1.7 % after the lag fix (777).

No variant yet gives a phase multiplier within 1e-2 of 1 together with no unstable modes. The best balance is still
767's inline forced-pivot closure (0.9956, with a 1.22 pair).

Next (mechanism-first, not another variant): measure the splitting error of M0BLK directly. One disc step from
ẏ(t_n) with exact edge data and the m = 0 overwrite, compared with ẏ(t_{n+1}), per m. If the error at m = ±1 is
O(H) larger than without the overwrite, the overwrite has to move inside the step: the swirl solve becomes a substep
of the disc's implicit stage.
