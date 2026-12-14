# 872 — An H¹-weighted coarse correction is worse, not better

I tried to make the coarse correction (866–868) norm-compatible with Petrov–Galerkin test space G·E:
  J_cG = Eᵀ G J E  (probeJcG.py: distance-2-of-distance-2 radial colouring, 35 colours × 100 = 3,500 probes, about 80 min on two processes; asmG.py adds the Ω border and the phase row),
  C_G = E J_cG⁻¹ Eᵀ G.

Memory: J_cG has 34M nnz for k ≤ 3 (splu fill 137M, does not fit next to the PC). For k ≤ 2, row-relative drop at 1e-6 gives an LU of 11.9M nnz, which fits.

Result (z1GG.py, power iteration in the H¹ metric of 871): on a **random** vector ‖Bv‖_G / ‖v‖_G = **53**, against 0.03–0.05 for P alone or for the Euclidean coarse correction. The G-weighted restriction is dominated by the stiff high-m directions (G spans 0.14 … 1.1e9), so the coarse solve injects large errors. **Dead.** Killed before convergence.

## Where the 𝒜 question stands (858–872)
- **For GMRES**, the two-level 𝒜 (coarse k ≤ 3 + per-k exact-mean reduced PC + outer deflation) is excellent: true-J GMRES reaches 9.2e-3 in 60 its, in 3.5 GB.
- **For NK's Z₁ in X = ℓ¹(H¹)**:
  - P alone: ‖I − PJ‖_X ≈ 149;
  - Euclidean coarse: 1.45e3;
  - G-weighted coarse: ≥ 53 on random vectors.

  The obstruction is strong non-normal (transient/Floquet) amplification at k = 1, low m, r ≲ 20. An 𝒜 with Z₁ < 1 must be an accurate inverse *in operator norm* on that set. Neither multigrid-type corrections nor deflation deliver that, because they were built for spectra, not norms.
- What does deliver it: the exact coupled inverse on the low-k set, i.e. a direct factorisation of the k-coupled reduced J for k ≤ 2–3 (865: ≈ 21 GB in the full basis; in the wake-aligned reduced basis the k ≤ 3 block is 4 × 19.4k ≈ 78k unknowns with the 885 band, so ≈ 2–4 GB **per harmonic pair** with fill). Plus the per-k PC above. Then Z₁ reduces to the high-k remainder, which is non-resonant (Lemma A).

The k-coupled reduced k ≤ 3 factorisation does not fit 6.3 GB next to everything else. It is the concrete item for a ≥ 32 GB machine.

Disk: the probe binaries were deleted after use. About 1.5 GB is free.
