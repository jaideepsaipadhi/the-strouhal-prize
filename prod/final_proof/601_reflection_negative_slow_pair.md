# 601 — No significant interface reflection. The slow direction is a complex near-1 pair of Ψ, μ ≈ 0.87–0.89 ± 0.15–0.17i. On its subspace ‖(I−Ψ)⁻¹‖ ≈ 8.2–8.6, so b ≳ 8.

## Reflection test (refl.py)
Input: a localized blob at 35<r<45 (45 radial dofs, Gaussian in m with width 4, i.e. downstream-localized in θ), one Ψ application.

Result: the amplitude ratio is **0.034**. Of that remainder, 12% is at r<30 and the rest at 30–48.

So almost all of the blob leaves the disc or is dissipated (the random radial profile is noisy, so part of the loss is viscous). There is no evidence of gross reflection at R=48. The 600 suspicion is withdrawn. The pile-up at 30–48 in Ψ^k x is the trailing wave train of a slowly decaying near-body source, which supplied the steady 5–15 share for k=0..4.

## DMD on the saved iterates x, Ψx, …, Ψ⁷x (G-whitened)
The dominant pair is stable across ranks 3–6:

  μ = 0.870 ± 0.152i (r=3,4), 0.891 ± 0.170i (r=5,6), |μ| = 0.88–0.91

This matches the Krylov Ritz pair 0.872 ± 0.203i at k=16. The other DMD values (|μ| ≤ 0.84) are rank-unstable.

| DMD rank | ‖(I−A)⁻¹‖ (G norm) | 1/|1−μ_top| | eigvec cosine | fit residual |
|---|---|---|---|---|
| 2 | 8.17 | 5.01 | 0.55 | 0.29 |
| 3 | 8.24 | 5.01 | 0.55 | 0.28 |
| 4 | 8.22 | 5.00 | 0.55 | 0.26 |
| 5 | 8.23 | 4.96 | 0.48 | 0.22 |
| 6 | 8.61 | 4.95 | 0.48 | 0.16 |

## Reading
- The near-1 piece of Ψ off the phase direction is a **complex pair**, with |1−μ| ≈ 0.20. Its eigenvectors are far from orthogonal (cosine ≈ 0.5), which inflates the normal value 5 to about **8**.
- The slow ‖Ψ^k x‖ ≈ 1 plateau over 4 periods in 599/600 is this non-normal transient, since |μ|^4 ≈ 0.6.
- The Krylov σ_min in 597 (1/σ = 3.54 at k=16) was still converging toward this subspace value.
- This is a **lower bound** b ≥ 8.2, robust across DMD ranks, in the velocity norm on the phase complement. It is not yet an upper bound.
- Why it is a complex pair, when one would expect a real amplitude mode: Ψ is the Schur complement at μ=1, so its eigenvalues are not Floquet multipliers, and the amplitude mode's coupling to the exterior wave train can split into a pair. The physical content is that the slowest non-phase relaxation of the closed model has |1−μ| ≈ 0.2.

## What an NK certificate needs now
- **An upper bound on b.** By Lemma 598, b ≤ Σ_{k<N}‖Ψ^k‖/(1−‖Ψ^N‖). That needs sup over x, not one x. A route is to deflate the 2D pair exactly (spectral projector from the DMD/Ritz vectors) and bound the remainder by a few random-start power runs. The remainder has |μ| ≤ 0.84 and should contract quickly.
- With b ≈ 8–10, the NK conditions require a defect ‖F(x̄)‖ ≲ 1/(2 b² Z₂). Compared with today's 1.2–2.2% phase-test defect, that will need about a 10× tighter closure. The binding constraint is now **map accuracy**, not b.
