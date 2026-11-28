# 589 — Further cost cuts: cached exchange operators, angular truncation MM=64, 3–4 sweeps. One full-period map application is now ~250–330 s (was 2796 s).

## Profile per strip step (x1=100; prof.py)
Before: ext_vel_dec 0.18 s, eval_pts 0.031 s, profiles 0.026 s, psi_ind 0.005 s, RK4 step 0.09 s per substep. The disc stepper takes 65 s per full-period run (2 cores).

**Fix: cache the separable exchange operators.**
- The disc multipole field at the fixed strip points uses precomputed (R_c/r)^m e^{imθ}, so ext_vel_dec is now a matrix–vector product.
- eval_pts uses a sparse linear-interpolation matrix in r times cached e^{imθ} factors.

Both are exact to round-off (2.8e-17 and 1.1e-16), and the pair now costs 0.035 s instead of 0.21 s.

## Angular truncation
The phase mode's coefficient tail is 4.5e-4 for m>100 and 5.2e-3 for m>64. Full period, 3 sweeps, x1=100 + conveyor:

| MM | defect r<10 / 20 / 30 / 40 / 48 | μ | wall time |
|---|---|---|---|
| 160 | 0.0191 / 0.0099 / 0.0077 / 0.0113 / 0.0186 | 0.9974 | 480 s |
| 100 | 0.0191 / 0.0099 / 0.0077 / 0.0113 / 0.0186 | 0.9974 | 375 s |
| **64** | **0.0192 / 0.0101 / 0.0087 / 0.0132 / 0.0203** | **0.9974** | **254 s** |

This is consistent with the angular spectrum decay |ω_m| ~ e^{−2.1m/r} (524/530): inside r ≤ 48 the content beyond m≈64 is below the coupling error.

## Sweeps
Q converges at ×0.05 per sweep (5.3e-2, 3.8e-4, 1.9e-5). The m=0 datum converges more slowly (|dA0| 2.2e-2, 1.2e-2, 2.1e-3, 1.0e-4), which is why three sweeps give 1.9% where four gave 1.5% (588).

Use 4 sweeps (≈330 s at MM=64), or Aitken Δ² on A0 to keep 3.

## Ledger
| | full-period map application |
|---|---|
| 587 (x1=400, MM=160, 4 sweeps) | 2796 s |
| 588 (lemmas: m=0 erfc and far-wake conveyor → x1=100) | 642 s |
| 589 (caching, MM=64, 3–4 sweeps) | 254–330 s |

The disc stepper is now about half of the total. An Arnoldi with 13 vectors costs ~70 min. The next lever is a cheaper disc: the radial basis is p=10 with 345 dofs, which is needed near the wall (578), so the remaining handle is the time step.
