# 461 — near-field slow block by symmetric Galerkin with the angle-dependent strain (stokes_gal2d.py)

Form a(psi) = nu int|Lap psi|^2 - int s(r,th)|grad psi|^2, b(psi) = int|grad psi|^2 on 1 < r < b, clamped; basis
e^{i m th} (1-z^2)^2 P_j(z); Hermitian generalized eigh; s = time-sup strain eigenvalue sampled on the converged orbit.
(Replaces the non-symmetric collocation of 460, which produced spurious eigenvalues down to -11.)
| b | J | M | margin | # eig < 0.05 | lowest |
| 7 | 30 | 24 | 1 | 30 | -0.223 |
| 7 | 50 | 24 | 1 | 30 | -0.223 |
| 7 | 50 | 36 | 1 | 30 | -0.223 |
| 10 | 50 | 36 | 1 | 54 | -0.236 |
| 14 | 40 | 30 | 1 | 92 | -0.240 |
| 14 | 50 | 36 | 1 | 92 | -0.240 |
| 14 | 50 | 36 | 1.2 | 103 | -0.311 |
Converged in (J, M).  Galerkin (min-max) eigenvalues are UPPER bounds of the true ones, so these counts are LOWER bounds
for the true count; convergence in J, M is the evidence they are the count.  A rigorous version needs a lower-bound method
(Lehmann-Goerisch / Temple on top of these Ritz values, or homotopy) — standard. [O]
The angle-dependent majorant cuts the near-field block 4x against the radial majorant (b = 7: 30 vs 118).
Lowest eigenvalue -0.24 (not -3.26): the wall strain spike is too thin to bind a mode deeply.

Certificate total with the glue at b = 14, L = 30-40 (wall-pressure glue term ~0.15 / period, 459):
   near field ~92-103 + mid-field wake ~270 (Weyl, still heuristic) + multipoles ~40 + phase 1  =  ~400-415 columns.
