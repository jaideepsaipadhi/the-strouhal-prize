# 777 — Kelvin budget along the phase mode: the 2.3 % is a quadrature (timing) error, mostly a one-step lag in `lost`

Instrumented E inline/M0BLK (`floqc.DIAG` records GT0, mOWN·z, lost, mANN·z each step; `kelchk.py`, Y reset to
ẏ(0) each period, records converged). Period 4: Kelvin Γ_K = GT0 − own − lost + ann vs exact Γ(R, t) = 2πR u_θ(R) of ẏ.

- Error in the k = 1 harmonic: 2.22 % of Γ's, at **arg −1.51 rad** relative to Γ. That is almost pure quadrature, a
  timing error, not amplitude. The best real scale factor is 1.0013.
- Correlation of each term with the error: ann 0.915, own −0.444, lost −0.132, GT0 0.

Offline repair tests on the recorded terms (relative error of Γ_K):

| variant | error |
|---|---|
| as is | 2.48 % |
| ann advanced 1 step | 3.86 % |
| ann retarded ½ / 1 step | 3.40 % / 4.87 % |
| own ∓ 1 step | 7.5 % / 3.6 % |
| **lost lagged 1 step** (lost accumulated before this step's strip substeps) | **1.14 %** |
| lost lagged, per-term LSQ weights | 0.31 % (coefficients ann 0.9997, own 1.0008, lost 1.0102: all ≈ 1) |
| lost not lagged, per-term LSQ weights | 0.44 % (lost weight 1.085: compensating the lag) |

So the bookkeeping is correct term by term. Its defect is that `lost` (outflow + lateral flux through the strip
boundary during step n) is counted one step ahead of the own/annulus inventory. The overlap ring holds disc vorticity
injected from y(nH) (z[inI] = zD is set before the substeps and held), so the inventory effectively sits at nH while
`lost` already includes the flux to (n+1)H. With the lag fixed, all three weights are 1 to 1 %, and what remains is a
constant offset of the initial circulation (LSQ intercept −0.35).

Online (LOSTLAG=1 in Efwd_inline, closed loop): the error goes 2.15 → 2.06 → **1.71 %** over periods 1–3, still
converging, with scale 0.9994. That is less than the offline 1.14 %, because the loop feeds the edge swirl back
into z.

Next:
1. Make the inventory and the flux simultaneous. Refresh the overlap injection zD from y((n+1)H) after DC.step
   before evaluating own/ann. This needs u_R(n+1) before the disc step, so use one predictor–corrector pass (the
   PC machinery of 768).
2. Remove the constant offset: GT0 is set per period from g0 − ann + own at the start. Check it against Γ(R, 0) of ẏ.
3. Then recheck the M0BLK phase multiplier (776: ≈ 1.25). The target is the 580 level, |μ − 1| ≲ 1e-2.
