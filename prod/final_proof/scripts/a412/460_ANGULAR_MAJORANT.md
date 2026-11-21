# 460 — near-field count with an angle-dependent strain majorant

stokes_pot2d.py (Chebyshev r x Fourier theta collocation, clamped stream function, s(r,theta) = time-sup of the strain
eigenvalue, sampled on the converged orbit): b = 7, 36 x 96: 101 eigenvalues < 0.05 — BUT the lowest computed eigenvalue
is -11.4 while the true operator is bounded below by -sup s = -3.26: the non-symmetric collocation produces spurious
eigenvalues, so this count is NOT trustworthy (finer 44 x 128 run too slow on this box, stopped).  A symmetric Galerkin
(weak form nu int|Lap psi|^2 - int s|grad psi|^2 vs int|grad psi|^2) is required for a reliable 2-D count. [O]

Bracketing that is reliable:
- upper bound by min-max: the angle-dependent count <= radial-majorant count (s_rad >= s pointwise): b = 7: 118-121.
- Weyl with the angle-dependent s (int s dA from 448/453): (int_{r<=b} s dA + delta |D|) / (4 pi nu):
     b = 7: ~51,  b = 10: ~73,  b = 14: ~117.
  At b = 7 Weyl (51) is ~2.3x below the reliable radial count (118): the wall boundary layer (s ~ 3, thickness ~0.1)
  is badly served by Weyl.  Apply the same factor: b = 10: ~170, b = 14: ~270.
=> with the glue at b = 10-14, L = 30-40 (glue term ~0.15-0.25 / period, 459), the near-field block is ~170-270,
   and the certificate total ~170-270 + ~270 (mid-field wake) + ~40 (multipoles) + 1 = ~480-580 columns.
