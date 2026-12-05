# 767 — E was a waveform-relaxation sweep; stepping the m=0 edge solver inline puts the phase multiplier at 0.9956

1. What E actually was (floqc.Efwd). The m=0 edge solver runs over the whole period **before** the disc, fed by
   the previous period's forcing record F and the previous period's Kelvin record GK. So E is one Jacobi
   waveform-relaxation sweep of the coupled system. It has the same fixed points as the true period map, but a
   different spectrum. A lagged loop with gain > 1 makes the relaxation diverge, which is the 1.676 pair. And the
   phase multiplier is displaced to 0.957 by the lag in the same loop.

2. Inline variant (`floqc.Efwd_inline`, INLINE=1). The 1-D edge solver is stepped alongside the disc:
   - at step n the forcing comes from the current disc state y(nH), so the lag is one step instead of one period;
   - u_θ(R) comes from the current-period Kelvin GK[n], GK[n+1], which are available before DC.step(n);
   - the F and GK records become passive outputs; z0, emg and Qtab are carried as before.

   Arnoldi (`floqg.py`, OUT=/tmp/floqi, WSMOOTH=1, restricted space, 60 matvecs at ≈ 90 s each):

   | multiplier | modulus | cos with ẏ (disc vorticity, r < 47) | dominant block |
   |---|---|---|---|
   | −0.190 ± 1.204i | 1.2184 | 0.041 | GK readout 0.995, F 0.075, Y m=0 0.033 |
   | 0.99562 (real) | **0.9956** | **0.307** (the only aligned one) | z0 0.28, Qtab 0.18 |
   | 0.142 ± 0.877i | 0.8886 | 0.041 | |
   | −0.877 ± 0.088i | 0.8817 | | |
   | 0.568 − 0.633i | 0.8508 | | |

   Compared with the lagged E (744): phase mode 0.957 → **0.9956** (displacement 4.3 % → 0.44 %, at the level of
   580's 0.57 % exact-m=0 test), and the unstable pair 1.676 → 1.218.

3. What is left. An unstable pair at 1.218 (arg ±1.73) in the m = 0 / Kelvin channel. The Re = 50 cycle is stable,
   so it is still a model artefact. Candidates: the remaining one-step lag (forcing at nH used across the step
   instead of Crank–Nicolson Fp/Fn); or the Kelvin loop itself (strip circulation → u_θ(R) → m=0 disc → emission →
   strip), which 581–584 found hypersensitive.

Next: (a) INLINE with NOGK to separate the Kelvin loop from the edge-solver lag; (b) an implicit, predictor–corrector
forcing in the inline edge step to remove the one-step lag.

## 767b — INLINE + NOGK (Kelvin feedback cut), 60 matvecs
Multipliers: 1.2122 (pair, −0.188 ± 1.197i), **1.0266** (real, phase), 0.8885 (pair), 0.8829 (pair), 0.8542.
- The unstable pair is unchanged without Kelvin (1.218 → 1.212). So it is not the Kelvin loop. It sits in the
  m = 0 edge-solver ↔ disc coupling itself: the remaining one-step forcing lag, or the edge model.
- The phase multiplier goes 0.9956 → 1.0266 without Kelvin. With Kelvin on it is 0.44 % from 1, so the Kelvin
  closure *helps* the phase mode in the inline scheme. This is the opposite of the lagged-E reading in 766.3.
Next: remove the one-step lag (predictor–corrector: step the disc with predicted g, recompute F(n+1),
Crank–Nicolson edge step with (F_n, F_{n+1}), redo the disc step).
