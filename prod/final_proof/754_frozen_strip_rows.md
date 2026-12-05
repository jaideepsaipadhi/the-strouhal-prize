# 754 — The two μ=1 "strip modes" of 753 are frozen Dirichlet rows; restricted space, clean band

Cause (read off the code, no new computation). In `cstrip/libstrip.c`, `rhs()` sets the tendency to zero on the
lateral rows j = 0 and j = ny−1 for i = 0..nx−2 (`r[i*ny]=0; r[i*ny+ny-1]=0`). The outflow column i = nx−1 is
overwritten by the upwind formula, and column 0 by the disc inflow (z[inI]=zD). So the 2·255 = **510** entries
z0[i, 0], z0[i, ny−1], i = 1..nx−2, are never updated: they are Dirichlet data, the far-field vorticity at y = ±12.
E acts as the identity on them, which gives a 510-dimensional μ = 1 eigenspace. Arnoldi found 2 of them.
They are not a conservation law and not phase.

Correct function space. The orbit carries base-flow values there, so a perturbation must vanish there. The
restriction is exact: the frozen rows form an invariant subspace (they map to themselves), so zeroing them on
input keeps them zero on output. `nkmf.Rp` now zeroes them together with Im(m=0), and the deflation basis U is
built inside the restricted space.

Checks.
- The 744 Floquet vectors with μ ≠ 1 have frozen-row share 5e-4..3e-3, which is ~0 within Arnoldi tolerance, as
  they must. The two vectors 744 called the "phase Jordan block" have shares **0.3 and 0.1**, so that block was
  contaminated by the frozen-row eigenspace. Whether a clean phase μ=1 survives in the restricted space must be
  rechecked before the unfolding is set up.
- The 753 band vectors had shares 0.15–0.36. That was mixing through the unrestricted orthogonal projector,
  not physics. So 753's band had to be recomputed.

Rerun (`floqd.py`, restricted, 61 matvecs). Deflated-map multipliers:
  0.7871 (real, neg.), 0.7766 (pair), 0.7731 (pair), 0.7213 (pair) | 0.6088 (pair), 0.5850 (pair), 0.5707 (pair), 0.5389.
No μ = 1 remains. The 0.72–0.79 band is real (values within 0.01 of 753's). Deflating its 7 modes (basis 13 → 20)
leaves a spectral radius of **0.609**.

Consequences.
1. All earlier full-space operator-norm estimates on the extended state (748–752) included 510 neutral
   directions. In those, ‖(QE)^K‖ ≥ 1 for every K, so no adapted-norm contraction was ever possible there. The
   transient numbers (246/340/91) were dominated by low-m disc directions and should move little, but they must
   be remeasured in the restricted space.
2. The same frozen rows sit inside Ψ (the Picard fixed point over 16 periods) and the strip adjoint. Earlier
   strip/Ψ numbers that took suprema over the full strip state need the same restriction checked.

Next: add the 7 band modes to the deflation (radius 0.609), recheck the phase eigenvalue in the restricted
space, and remeasure the k = 4, 8 transient.
