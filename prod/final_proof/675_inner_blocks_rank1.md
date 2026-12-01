# 675 — Inner-disc mean-flow blocks built and factored in seconds; D₁ has exactly one critical direction

Setup (scripts/a412/p1.py, p2.py): the R48M176 orbit's ψ (and ψ′, ψ″) on r ∈ [1, 12], |m| ≤ 48, all 21 harmonics,
re-fitted by least squares onto a gal core with GAL_R = 12, nj = 61 (fit residual 5.2e-4).
time_mean_block(k) with bm = 24 → N = 97·61 = 5,917 complex, nnz 3.9e6, sparse LU 13 s.
The r = 12 closure is gal_bc's free-Oseen DtN, a placeholder for the gluing of 674. Norms are coefficient ℓ²
(gal basis, not yet Gram-weighted), so only RATIOS are meaningful here.

Smallest singular values (subspace iteration, 30 its):
| k | σ₁ | σ₂ | σ₃ … σ₆ |
|---|---|---|---|
| 0 | 3.6e-5 | 9.4e-5 | 1.2e-4, 2.3e-4, 2.6e-4, 3.7e-4 (cluster, no gap) |
| 1 | **7.6e-6** | **6.9e-4** | 1.62e-3, 1.66e-3, 1.76e-3, 1.76e-3 |
| 1 (bm = 40) | 7.8e-6 | 6.9e-4 | same (m-coupling truncation converged) |
| 2 | 1.1e-3 | | |
| 3 | 1.7e-3 | | |

## Reading
- **672's mechanism is confirmed:** the mean-flow operator at the shedding frequency has ONE isolated
  near-singular direction (Barkley's marginal mean-flow mode). The gap is 91×, and after it D₁ is as well
  conditioned as D₂, D₃. Rank-1 deflation per k = ±1, exactly as planned. The next value (6.9e-4) is only ~2.4×
  below the uniform level, so P may need rank 2 to make θ comfortable.
- k ≥ 2: uniformly invertible at the same level. These are the "easy" harmonics.
- k = 0: a cluster of small values with no gap. That is the steady (ω = 0) problem, where the free-Oseen closure at
  r = 12 has no frequency damping (ε₀ = 0, the Oseen/Stokes long-wave direction, 621). It is an artefact of the
  r = 12 truncation plus the k = 0 closure. In the glued problem k = 0 is handled by the mean-flow marching (A2) and
  the weighted far field (Lemma O), not by this block.

## Next
1. Put the norms in physical form (Gram matrix of the vorticity L² / H¹ velocity norm on r ≤ 12) so σ's are true
   resolvent bounds, and then certify D_k on the complement of the critical direction by LDL inertia (same
   machinery as 625; the size is now trivial).
2. Measure E (harmonic coupling through the street amplitudes, k ± q blocks via gal_jac.block(k, kp)) and get θ.
3. Replace the r = 12 free-Oseen closure by the Lemma G gluing to the strip/outer blocks.
