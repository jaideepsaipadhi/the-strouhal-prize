# 587 — Full-period phase-mode test of the closed model (disc + conservative strip + 1D m=0): defect 1.2% near the body, Rayleigh μ = 0.9986

Setup: c48SF (the p=10 basis export with NST=164, i.e. 16.4 = T + 2e-3), couple_abc with M01D + GKCONS + DECOMP, DOV=2, x1=400, 4 sweeps.

The iteration converges geometrically:
- |dQ|/|Q|: 1.6, 5.3e-2, 1.2e-3, 2.2e-5;
- |dA0|: 2.1e-2, 1.1e-2, 1.8e-3, 1.0e-4.

Each sweep takes ~700 s on 2 cores; the strip dominates.

| test | defect r<10 / 20 / 30 / 40 / 48 | μ (r<20) |
|---|---|---|
| **closed model, one full period** | **0.0121 / 0.0068 / 0.0057 / 0.0089 / 0.0171** | **0.9986** |
| same, half period (586) | 0.0077 / 0.0072 / 0.0085 / 0.0129 / 0.0227 | 0.9993 |
| (573) old integ6c, full period | 0.107 / 0.052 / 0.038 / 0.042 / 0.098 | 0.980 |
| (571) old, RO=60, full period | 0.47 near body | |

Floor from the period mismatch: |x̄′(16.4) − x̄′(0)|/|x̄′(0)| = 6.7e-4.

So over a full period the closed model reproduces the exact eigenvector to ~1%, and the eigenvalue to 1.4e-3. This is the first period map in the project whose known eigenpair is right at the percent level.

## Cost, for the next step
A single application of the map costs ~4 Picard sweeps × 700 s ≈ 47 min. An Arnoldi with ~13 vectors is ~10 h, which is too slow. The levers are:
1. a warm start from the previous Krylov vector's exchange data, which should give 2 sweeps;
2. a coarser strip far from the disc (h=0.5 beyond x≈100), which needs an accuracy check;
3. the strip in C (it is numpy RK4 with FFT Biot–Savart; a C port is ~10×).
