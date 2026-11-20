# 441 — angular resolution is the binding constraint, and the inner zone is the worst of it

mtail.py: tail of gal's vorticity in the top 8 angular modes, relative to max over m (coupled_sg4 orbit):

| r | M | k0 | k1 | k2 |
|---|---|---|---|---|
| 5 | 48 | 3e-6 | 5e-5 | 1e-3 |
| 10 | 48 | 1.4e-3 | 4.7e-3 | 4.5e-2 |
| 20 | 48 | 5.6e-2 | 9.4e-2 | 2.2e-1 |
| 30 | 48 | 2.0e-1 | 1.5e-1 | 1.9e-1 |
| 38 | 48 | 2.4e-1 | 1.1e-1 | 1.9e-1 |
| 45 | 128 | 5e-5 | 3e-5 | 1.3e-4 |
| 60 | 128 | 2.3e-3 | 2.0e-3 | 1.2e-2 |
| 99 | 128 | 1.5e-2 | 8.2e-3 | 2.0e-1 |

The inner zone (M = 48 to r = 40) does not resolve the wake beyond r ~ 10.  Required M ~ 128 sqrt(r/45):
r = 20: 85, r = 99: 190.  Test 9,10,128,10,G40:10 with M_in 48 -> 64 (fixed g rg6): Omega 0.3831329 -> 0.383182,
C_D 1.40472 -> 1.40526 — 5e-5 in Omega, 5e-4 in C_D from the inner zone alone, not converged.
Harmonic amplitudes max|c_k|: 0.73, 0.17, 2.9e-2, 8.2e-3, 2.0e-3, 5.1e-4, 3.4e-4, 6.1e-5, 6.8e-6, 1.1e-6, 1.1e-7 (K=8 enough).
Brute force (M ~ 96 inside, 192 outside) needs ~2-3x the memory of the current 277k-dof run: does not fit in 8 GB.
