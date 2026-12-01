# 671 — Sizing the harmonic-balance certificate for b: it does not fit this machine

gal already builds the harmonic-balance Jacobian blocks (gal_jac.block(k, kp): complex-linear dR_k/dc_kp,
m-coupling |m − m'| ≤ bm). R48M176 orbit: K = 10, M = 176, n_radial = 177, elements 6 × p 10, zone 8/96.
Unknowns ≈ (2K+1)(2M+1)n ≈ 21·353·38 ≈ 2.8e5 complex (the 573,643 real unknowns of the seed).

Coupling structure:
- k ↔ k′ through base harmonics q = k − k′. Near the body |a_q| decays by ~3–5× per q, so keeping |q| ≤ 3 means
  7 block diagonals;
- m ↔ m′ through the base flow's azimuthal content. That is wide near the body; with bm = 16 there are 33 diagonals;
- each (m, m′) sub-block is dense n×n (radial spectral basis, n ≈ 38).
nnz ≈ 21·7 (k-blocks) × 353·33 (m-pairs) × 38² ≈ 2.5e9 complex ≈ 40 GB. Sparse-LDL fill multiplies that.
**This machine has 2 cores and 7 GB (the far-field LDL at dx = 1 already ran out of memory).**

## Options
1. **Pod run** (≥ 256 GB, many cores): assemble J_HB from gal_jac.block, apply the 625 inertia certificate to
   J_HB*J_HB − s²I with balanced block scaling, and bound the time tail |k| > K and the m-tail by 668–669.
   This is the direct route. It also removes the Krylov leakage problem (670) entirely.
2. **Reduced-resolution certificate + transfer** (as for the far field, 638–646): certify on a coarse
   HB discretization (e.g. M = 64 in the inner disc, K = 6), then bound the coarse→fine gap by the
   symbol/energy method. Near the body the gap estimate needs the coefficients' regularity (smooth, 1/r
   geometry), so it is harder than in the far field. Feasible here only for M ≲ 64, K ≲ 4 (nnz ~ 1e8).
3. Keep b as the measured 9.4 and state it as the single unproved numerical input. Not prize-grade.
Option 1 is the honest path to prize grade. Option 2 is worth a pilot here to see the coarse value and its
sensitivity before committing pod time.
