# 780 — The coupled-model history says the phase mode was right to 0.3–1.5 % before cpladj. The current map is a regression.

What the earlier docs measured, all on the p = 10 basis (c48S / c48SF / c48U lineage, couple_abc):
- 578: with exact exterior data the disc reproduces the phase mode to 0.47 % at T/2 (r < 10). The 2.7 % floor of 576
  was the p = 8 basis.
- 587: the closed model (disc + conservative strip + 1-D m = 0 with GKCONS, x1 = 400) gives defect
  0.0121 / 0.0068 / 0.0057 / 0.0089 / 0.0171 over a full period, **μ = 0.9986**.
- 589: with x1 = 100 + far-wake conveyor (the configuration cplstep inherits): 0.0148 / 0.0078 / 0.0064 /
  0.0110 / 0.0186, **μ = 0.9973**.
- 593+: ‖Ψφ‖/‖φ‖ = 1.006 at X1 = 100.

What the current Picard-closed map (cpladj.psi_fwd, the adjoint-ready rewrite behind E) gives on the same test
(766, and rerun here without WSMOOTH, `psishift2.py`): defect 0.046 / 0.035 / 0.034 / 0.037 at r < 10 / 20 / 30 / 47,
Rayleigh **1.039 / 1.027 / 1.023 / 1.022**. With WSMOOTH it is 0.043 / 0.033 / 0.032 / 0.036, so the strip base
is not the difference.

So the cpladj/floqc map is ≈ 3× worse on the phase mode than the couple_abc model it was meant to reproduce, and
its eigenvalue sits on the other side of 1 (1.02 against 0.997–0.999). The m = 0 closure investigation of 767–779
was done on this regressed map. Its qualitative findings stand (the lagged sweep, the double-forced m = 0 loop, the
broken slope pivot, the exact 1-D swirl model, the Kelvin lag). But "how close to 1" questions should be asked
of a map that first reproduces 589.

Two corrections:
- 779 reading 2 ("the plain disc drifts 1.5 % in m = 1 in 0.4"): 578 shows the p = 10 disc with exact exterior
  data at 0.3–0.5 % over T/2. My exact-data test built q_m from unconstrained fits, not from the analytic phase
  mode (phaseall/nest.py), so its m = 1 boundary data were not exact. Withdrawn as a statement about the disc.
- 776–778: the 1.25 under M0BLK and the Kelvin 2 % were measured on the regressed map, so they bound nothing about
  the 587/589 model.

Next: regression hunt, mechanism first. Run one period of couple_abc (589 configuration) and of cpladj.period_fwd
from the identical phase-mode input, and compare block by block (the Q tables, A0, GK, the strip state at x = 50,
100) to find where they part. Candidates in order: the m0lib JAX edge solver vs couple_abc's M01D, the CHIST/CFAR
far-wake kernels vs the conveyor, and the DOV/overlap handling in drive_jit.

## 780b — Caveat: the comparison is not like-for-like; the "regression" is unproven
1. 696 validated cplstep (the per-step Schur map underlying cpladj/floqc) against couple_abc to **2.0e-5** on a
   test vector. So cpladj *is* the couple_abc model of that time, and a large regression inside cpladj is unlikely.
2. The 587/589 defects are velocity defects against phaseall's ∂_t x̄, with the boundary (pivot) values carried
   consistently. 766/780 measure **vorticity**, because the pivot value of Ψ's output is not the row-A–inclusive
   ψ(R) of the unconstrained ẏ fit. Measured in velocity on the same run, the defect is 0.55 / 0.45 / 0.42 / 0.53 /
   0.54 (r < 10 … 48). That is dominated by the harmonic (r^m) part carried by the pivot and row-A data, so it is a
   representation mismatch, not dynamics.
3. So 3.6 % (vorticity, this map) and 1.5 % (velocity, 589) are different measures. The Rayleigh quotients also
   differ in kind: 1.02 here is on vorticity; 0.997–0.999 there is on velocity at r < 20.

What stands: the phase mode is present in the coupled linearization to a few per cent (766), and E's real mode
near 1 is it (767). What is withdrawn from 780: the claim that cpladj regressed relative to couple_abc. A clean
comparison needs Ψ's output pivot augmented with its final Q row (y_p = s·y + Q_T), then velocity against
phaseall's ∂_t x̄(T), which is exactly 589's measure.
