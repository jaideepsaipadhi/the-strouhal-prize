# 883 — Why the coupled |k| ≤ 2 defect stays above 1: GMRES, the phase mode, and bordering

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

## Infrastructure
- server.py now dumps the built PC (protocol-5 pickle, 2.7 GB) and reloads it, so an environment restart no longer costs the 2 h build.
- `_BandLU` is picklable, and DLUw is a picklable mmap'd dense inner LU.

## GMRES on the coupled k ≤ 2 system (right-preconditioned, H¹ inner product, random rhs)

| PC | 6 its | 10 | 14 | 18 | 22 | 30 |
|---|---|---|---|---|---|---|
| PD (deflated GS, 882) | 0.992 | 0.23 | 3.6e-3 | 4.5e-5 | 9.9e-7 | ≈1e-6 (floor) |
| P (exact per-k blocks) | — | — | — | 0.90 | — | 0.041 |

With PD the residual stagnates for about 7 iterations, then converges superlinearly. That is the signature of a handful of bad eigen-directions plus a well-clustered rest.

## The phase mode is a near-null of the truncated, unbordered J
- ‖J ∂_θx‖_{H¹}/‖∂_θx‖ = 2.4e2, against about 5e9 for a random vector, i.e. 5e-8 relative.
- Recycled-Krylov deflation built on the unbordered system has σ_min(H̄) = 4e-6, and the resulting PC blows up to ~1e8. So every unbordered |k| ≤ 2 measurement (880–882) is contaminated by the phase near-null. The NK operator is bordered, and Ω/phase must be included.

## Bordered DF = [J g_Ω; φᵀ 0] with border-Schur PC (Ω weight 3.488²)

| vector | PD-bordered | P-bordered |
|---|---|---|
| random (3 seeds) | 0.027–0.032 | 0.036–0.039 |
| 881 worst (P) | 0.092 | 16.7 |
| 881 worst (GS) | 2.60 | 0.94 |
| 882 worst (deflated) | 3.29 | 1.50 |

Bordering removes the phase part of the defect, but the 882 worst vectors still give about 3 under PD. So the k = 1 coupled sector (8 eigenvalues of M with |λ| > 1, non-normal remainder) is a genuine obstruction, not just the phase mode.

## Where this leaves Z₁
- A fixed linear 𝒜 that works exists in principle: 𝒜 = p(PD·DF)·PD with a degree-~25 GMRES polynomial gives about 1e-6 residuals on single right-hand sides.
- Certifying ‖q(PD·DF)‖ < 1 by power iteration needs about 50 PC+J applications per step, roughly 10 h on this box per estimate.
- An exact coupled k ≤ 2 factorisation does not fit in 6.3 GB.
