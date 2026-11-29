# 590 — First Arnoldi on the closed coupled period map. The phase mode is found at μ = 1.043 (G-cosine 0.996), with the Ritz residual 3.5e-2. The rest of the spectrum has not converged in 14 vectors.

**Operator.** State = (disc y at MM=64, p=10 basis; strip ζ on 36<x<100; conveyor line circulation on a fixed grid of spacing U_c·dt, 20000 cells up to x ≈ 1080).

One application is couple_abc with 3 Picard sweeps (4 disc runs), M01D + GKCONS + DECOMP + CONV, DOV=2. It takes ~260 s. Strip and conveyor state go in and out through ZIN/ZOUT; the conveyor grid shifts exactly one cell per substep.

**Start vector.** The phase mode's disc part plus 10% noise, with zero exterior. The inner product is plain l2 on the packed state.

| k | leading |μ| |
|---|---|
| 3 | 1.111, 0.371² |
| 6 | 0.893, 0.735², 0.714² |
| 10 | 1.035, 0.908², 0.893², 0.793 |
| 14 | **1.043**, 0.887², 0.779², 0.758², 0.732 |

Leading Ritz pairs at k=14:

| μ | Ritz residual | disc share (coef norm) | G-cosine with exact phase mode |
|---|---|---|---|
| 1.0429 | 3.5e-2 | 0.07 | **0.996** |
| 0.723 ± i… (|0.887|) | 0.20 | 0.09 | 0.51 |
| 0.393 ± i… (|0.779|) | 0.26 | 0.11 | 0.26 |
| −0.277 ± i… (|0.758|) | 0.22 | 0.07 | 0.07 |

## Reading
- **The phase mode is identified**: cosine 0.996 on the disc part. But its Ritz value, 1.043, is 4% high, and the residual is 3.5e-2, so it has not converged. The direct test (587–589) gives μ ≈ 0.997 on r<20, so the Ritz error comes from the Krylov space, not from the map.
- **The Krylov space is dominated by the exterior**: the disc is only 7–11% of the norm. The conveyor is a pure shift, so it is nilpotent on the truncated grid with large non-normal transients. The strip is convective too. Plain-l2 Arnoldi therefore spends its vectors on transport transients, and the non-phase Ritz values (residuals 0.2–0.26) cannot be trusted yet. This includes the expected amplitude mode, μ_a ≈ 0.80.
- 3 sweeps leave the m=0 datum at ~2e-3 (589). That adds noise of the same order.

## Next
1. A disc-weighted energy inner product (exterior weight ≪ 1). Eigenvalues are inner-product invariant; convergence is not.
2. Eliminate the conveyor from the state. It is outflow-only: its effect on the disc is a known multipole sum of shifted circulation, so its contribution can be folded into a causal history term rather than carried as Krylov degrees of freedom. Or truncate it at x ≈ 300, where (R/x)^m ≤ 0.16 for m=1.
3. 4 sweeps, or Aitken on A0.
4. Then 20–30 vectors, or a shifted power/Arnoldi targeting |μ| ∈ [0.6, 1].
