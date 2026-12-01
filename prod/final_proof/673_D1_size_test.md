# 673 — First step of 672 on this machine: D₁ builds, but its factorization does not finish

/tmp/tmb.py: State.from_x(R48M176 seed), env from the seed meta with GAL_BC_G = /tmp/g48_M176.npz (g48_sec.npz has
M = 48 rows and fails to broadcast against M = 176):
time_mean_block(st, k=1, bm=8): **62,481 × 62,481 complex, nnz 2.2e7, built in 157 s.**
(nm = 353 azimuthal modes × nj = 177 radial dofs; bm = 8 already truncates m-coupling the wake needs, ~30.)
Sparse LU (COLAMD) for a power-iteration estimate of ‖D₁⁻¹‖ did not finish within 10 min on 2 cores / 7 GB.
The inertia certificate (LDL of the real embedding, 1.25e5, with fill) is further out of reach.

So even the single-frequency block of 672, at gal's full resolution, is beyond this machine. Reductions that keep it
mathematical:
- radially varying truncation m_N(r) ≈ 4r (669) instead of M = 176 everywhere: in the inner disc r ≤ 12 that is
  m ≤ 48, i.e. ~97 modes instead of 353 (≈ 3.6× fewer unknowns, ~13× fewer nnz);
- outer annulus r > 12 handled by transit domination (no recirculation there, convective only), as in the far field,
  with the inner↔outer feedback bounded like 657;
- then D₁ on the inner disc is ~97 × (radial dofs in r ≤ 12, ~60) ≈ 6e3 complex: trivially certifiable here.
The cost is a second interface (r = 12) and a transit bound for an annulus that still has wake shear. Both are
the same mathematics already done for the far field.
