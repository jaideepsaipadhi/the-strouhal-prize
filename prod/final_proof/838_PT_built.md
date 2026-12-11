# 838 — Transpose of the Oseen preconditioner: built and verified (5e-13 / 1.4e-12 dot test, about 1 s per application)

`jt.PT(P, w)`: the adjoint of OseenPC.apply in the real packed inner product, zone layout. Chain:
- **Bordering:** rank-1 φ/z/Schur.
- **Packᵀ:** unpack with multiplicities 2/4.
- **P_S, make_real:** orthogonal projections, self-adjoint.
- **Conjugate fill −k ← +k:** fold back onto +k.
- **Per k ≥ 0:**
  - zone gather;
  - implicit-Woodbury adjoint, (I − S E)S transposed to Sᵀ(I − EᵀSᵀ), with lu_solve(trans=2);
  - SuperLU solve(trans='H') with the conjugated row/column scalings;
  - the f32-refinement recursion transposed (the Neumann sum in Tᴴ = I − Bᴴ L^{-H}; inactive at f64);
  - scatter.
- **Unpackᵀ:** pack_adjoint.

Production (bm = 0, f64, 0.7 GB): ⟨w, Pv⟩ vs ⟨Pᵀw, v⟩, relative 5.0e-13 and 1.45e-12. P takes 0.7 s, Pᵀ 1.0 s.

With 837, every factor of a space-time NK is now available in both directions: J (2.5 s), Jᵀ (5 s), P (0.7 s), Pᵀ (1 s).

Remaining for (b): a *contracting* linear 𝒜. With bm = 0, I − PJ has a large set of eigenvalues above 1 (831: Ritz values up to 142, all of the first 80 above 1). The base flow's oscillating harmonics couple k ↔ k±1, and bm = 0 leaves that coupling out entirely. Options:
1. **bm = 1 PC** (k±1 coupling), 7.6 GB at M = 176: over budget. It fits at a reduced size (memory ∝ M, about 4 GB at M ≈ 96). NK would then run at reduced resolution, with the truncation pushed into Y.
2. **Deflation of I − PJ** by a recycled invariant subspace. Viable only if the count of |λ| > ½ is in the low hundreds; to be measured with a longer Arnoldi run (≈ 3 s per step).
3. **Frozen GMRES polynomial**: unlikely to contract uniformly with spectrum out to |λ| ~ 140.
