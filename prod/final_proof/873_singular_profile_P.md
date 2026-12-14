# 873 — Singular profile of I − PJ in the H¹ (X) metric: a slowly decaying head, not a few outliers

GKL in the G-inner product (gklG.py): T* = G⁻¹BᵀG, PCG solve each step. 30 steps at about 4.5 min each. B = I − PJ, with P = the per-k exact-mean reduced PC (no coarse correction, no deflation) and J = the true k-coupled reduced Jacobian with the phase row on.

Ritz singular values after 30 steps (the top 8 had converged by step 16 and did not move afterwards; the rest are GKL interior estimates):

152.3, 148.8, 105.2, 51.3, 40.4, 31.9, 28.9, 28.5, 22.7, 22.1, 17.5, 17.5, 16.0, 15.4, 14.2, 13.7, 12.8, 12.5, 11.8, 9.9, 9.8, 8.3, 7.7, 6.2, 4.0, 3.7, 2.3, 1.5, 0.73, 0.01

- 28 of 30 Ritz values exceed 1. The decay is roughly geometric from 150 to about 10 over 20 values, and the tail beyond 30 is not resolved.
- A random vector gives about 0.03 (871), so the defect lives on a subspace of dimension **tens to perhaps a few hundred**, not on 2–3 outliers.

## What this means for a low-rank repair
A norm-reducing correction of the form I − 𝒜′J = (I − PJ)(I − QJ), with Q = V(LᵀJV)⁻¹Lᵀ, needs range(I − QJ) to be G-orthogonal to the bad right-singular space V. That forces Lᵀ = VᵀG J⁻¹. So it needs r accurate solves with Jᵀ, which is about 100 two-level-preconditioned GMRES iterations each, i.e. hours per vector at r ≈ 100–300. That is not viable here. A cheaper L (e.g. Pᵀ-based) leaves the oblique projector unbounded in G-norm, the same failure mode as the deflations in 870.

## Conclusion
In the norm the NK theorem needs, the per-harmonic PC misses a **sizeable subspace** (≥ 30 directions above 1, top 150) at k = 1, low m, r ≲ 20: the transient/Floquet set. The tools that worked spectrally (coarse corrections and deflations, 866–868) do not work in norm (870–872). A small low-rank norm repair is not available either.

The only 𝒜 left that targets Z₁ < 1 directly is the **exact k-coupled factorisation on the low-k set** (872). On this box (6.3 GB, 2 cores, about 1.5 GB of free disk) it does not fit.
