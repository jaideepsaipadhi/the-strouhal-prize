# 543 — Measured: per-period cost 18 min → 47–90 s by time-step economy. The GEMM-batching gain claimed in 541/542 is retracted.

## Profile of integ6c (gprof, MM = 256, nb = 177; one thread)
- Per step (H = 0.04, M = 5 Lobatto, K = 10 sweeps): 94 Fexp + 90 Fimp + implicit solves, about 2 s.
- Self time: **Fexp 50%** (bmul plus pointwise loops; the FFTW time is outside the profile), **bsolve 29%** (banded Cholesky, KB = 15),
  **bmatvec 14%**.
- **bmul is already sparse:** each quadrature row has p + 1 = 11 nonzero basis functions out of 177. A dense GEMM batching would do 16× more flops,
  so **the 10–20× batching factor of 541/542 is retracted.** Batching gives only cache and FFT-plan reuse, at most about 1.5×.

## Time-step economy: forced Y₀ run over t ∈ [0, 2.8], relative L² difference against the fine run (H = 0.04, M5, K10)
| H | M (Lobatto nodes) | K (sweeps) | rel. diff | wall time (2.8 time units) | per period (16.4) |
|---|---|---|---|---|---|
| 0.04 | 5 | 10 | reference | ≈ 190 s | ≈ 18 min |
| 0.1 | 3 | 3 | 6.0e-5 | 11 s | ≈ 65 s |
| 0.1 | 4 | 4 | **1.3e-6** | 16 s | **≈ 90 s** |
| 0.2 | 4 | 4 | **4.4e-5** | 8 s | **≈ 47 s** |
| 0.28 | 4 | 4 | 2.6e-4 | 6 s | ≈ 35 s |
| 0.4 | 5 | 5 | 1.8e-3 | 7 s | ≈ 40 s |
| 0.4 | 4 | 4 | 4.1e-2 (too coarse) | 4 s | |

This is the hardest case: tail-forced, high-m content. Band functions are smoother, so their error is smaller. For the certificate the numerical error
is not a modelling assumption: it enters the a-posteriori defect bound (537). So 4e-5 relative is acceptable.
**Choice: H = 0.2, M = K = 4, about 47 s per period. Use H = 0.1 for the Y₀ run.**

## Revised total for the probing certificate (541/542)
≈ 30 period-equivalents × 47 s ≈ **24 min float**; with a-posteriori residual validation (×2), **≈ 50 min**. Dense algebra: minutes.
This corrects 542's "≈ 10 min", which relied on the retracted GEMM factor.

## Cheaper still, if needed
- bsolve dominates after Fexp. The banded Cholesky could be replaced by a precomputed per-m dense inverse of the small (nb = 177) matrices:
  that is 177² per m against 177·15·2, i.e. *more* flops, so no.
- Alternatively, drop NM to the buffer requirement, m ≤ 195–243 against 256 (−10–25%).
- Run the two OpenMP threads over independent probes instead of inside each FFT/bmul. Parallel efficiency then goes to about 2×.
