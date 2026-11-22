# 480 — KW = 6 coupled loop: round 1 done, round 2 stalled

## Round 1 (/tmp/K, seed latfix Fg2)

- W at KW = 6 (LU32, couple3) gives |f| = 4.6e-5 against Fg2's own data.
- gal Newton converged to |R| = 5.0e-8.
- **Ω = 0.3831232**, St = 0.1219519, C_D = 1.405098. The shift from KW = 3 is −9.3e-6.

Ω history:

| step | Ω |
|---|---|
| pre-fix | 0.3831584 |
| lateral fix (475) | 0.3831325 |
| KW = 6 | **0.3831232** |

Saved as data/re50/kw6_Kg1_orbit.npz and kw6_Kw1_w.npz.

## Round 2

- The Anderson step (m = 1, γ = 0.70) gave |f| = 2.2e-4, against 4.6e-5 in round 1.
- **The jump is almost entirely k = 1 g_A at r = 100.** W's k = 1 data moved by 2.9e-4, while every other k moved by ≤ 2.4e-5.
- 2.9e-4 / |g_A,1| (0.118) ≈ 2.5e-3, which matches a **time-phase rotation of about 2.5e-3 rad**. The candidate cause is a gauge mismatch between gal's phase condition and W's street phase. Ω changed by 9e-6, which explains only about 1e-4 of it.
- gal Newton then stalled: GMRES sat at a relative residual of 0.569 for more than 650 iterations, with |R| = 1.8e-4 dominated by k = 1. **Killed.**

## Next

1. Check the phase-gauge hypothesis by fitting g_A,1(Kw2) ≈ e^{iφ} g_A,1(Kw1). If |φ| ≈ 2.5e-3 explains the jump, pin W's time phase to gal's phase functional before computing g. One line in the post stage.
2. Redo round 2 with plain relaxation (mh = 0, θ = 0.7) from Kg1.

## Phase-gauge test (done)

Best fit of g_A,1(Kw2) to c·g_A,1(Kw1): |c| − 1 = 5e-5 and arg c = 1.75e-3 rad. The k = 2 and k = 3 per-harmonic phases are 1.58e-3 and 1.98e-3, so there is a consistent time shift of about 1.7e-3 rad.

**But the residual after the fit is still 2.2e-4, against 2.9e-4 raw.** A pure phase gauge explains only about 25% of the jump. The rest is a genuine change in the shape of W's k = 1 trace at r = 100, between W solves from gal Kg1 and from gal Fg2 (Ω changed by 9e-6, inflow changed slightly).

Implication: at the 1e-4 level, the gal → W → g map is more sensitive than the fixed-point contraction seen at KW = 3 (|f| 7e-4 → 8e-5 → 4.5e-5). That sensitivity has to be understood before the loop can be pushed to 1e-5.
