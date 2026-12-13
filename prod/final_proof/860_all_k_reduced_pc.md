# 860 — The reduced-basis PC for all 11 harmonics fits the box, and each harmonic is preconditioned well; all-k GMRES needs many more iterations

## Fitting all k into 6.3 GB
The leaks and peaks found by tracemalloc in galred.build_pc:
- the Schur Z (95 MB per k) was retained;
- the A21 merge copies were retained;
- the dense border Aps (49 MB per k) was kept;
- the transients ab + lu were both alive at once;
- mmapped band pages counted toward the cgroup.

The fixes:
- chunked Schur;
- complex64 couplings (RED_C64_COUPLING: A21/A12/Aps/Asp; the factors stay in f64);
- band factors memory-mapped from disk with madvise(DONTNEED) after each solve (RED_BAND_MMAP);
- **build-and-dump** (RED_SAVE_DIR): a worker builds k = 0..10 one at a time, flat at about 2.1 GB RSS, and writes the factors to disk (4.2 GB band files plus 0.65 GB of blocks). The main process loads them (RED_LOAD_DIR: inner splu refactored from the saved A11, about 9 s) at **about 2.9 GB RSS** for the whole all-k PC.

The setup is unchanged from 859: reduced basis m0 = 16, n = 40, s = 1.2 (N = 203,330); probed exact-mean A22/A12/A21; exact interface Schur; inner band bm = 4.

## Quality per harmonic (J₀ restricted to one k)

| k | GMRES its | true relative residual |
|---|---|---|
| 5 (fresh build) | 100 | 1.5e-6 |
| 0 (fresh build) | 100 | 3.2e-6 |
| 5 (loaded) | 30 | 1.7e-2 |
| 9 (loaded) | 30 | 2.2e-3 |
| 2 (loaded) | 30 | 5.2e-3 |
| 0 (loaded) | 30 | 1.5e-2 |

Every harmonic behaves the same way: GMRES drops to about 1e-2 in 30 iterations and to about 1e-6 in 100. So the per-k PC is good, with a residual set of outlier eigenvalues per k.

## All k together
J₀ on all harmonics, GMRES(80): **0.14**. This is not a defect of any single block. GMRES has to resolve every harmonic's outliers in one Krylov space, so the iteration count adds up across the 11 k's.

Cost per iteration: about 14 s. The 4.2 GB of band factors are streamed from disk on each PC apply, and the Jacobian action takes about 2.5 s.

## What this means for 𝒜 and Z₁
- The PC is now a *good* per-harmonic approximate inverse that fits in memory. Each k leaves a modest outlier set, which shows as GMRES needing about 100 iterations per k for 1e-6.
- For a contracting 𝒜: deflate those outliers. Per k, take the Ritz vectors of I − P₍k₎J₀₍k₎ from a k-restricted Arnoldi (as in 849, now per k), giving 𝒜 = P + Woodbury on the outlier set. At a few tens per k, the total rank is a few hundred: 203k × 300 × 8 B ≈ 0.5 GB.
- Then the k-coupling (852: 0.2–0.8) and the Γ coupling (846–847) on top, measured with the full DF_true.

Speed: keeping the band factors of the most-used k in RAM (there is now about 3 GB of headroom) would cut the 14 s per iteration.
