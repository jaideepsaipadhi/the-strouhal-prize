# 880 — First coupled measurement on k ≤ 2 gives ≈ 1.06e5; the same build fails per-k checks, so the number is not trusted yet

## Setup
- pwc.py: PC with exact blocks at k = 0, 1, 2. Vectors are restricted to harmonics |k| ≤ 2, the true J is taken at the orbit, and Ω is dropped.
- Build options: RED_ORTH_BLOCKS=1 (k-separated reduced columns), RED_DLU_MMAP (dense inner factors parked on disk), OPENBLAS 2 threads, Schur chunk 512.
- Without ORTH_BLOCKS the reduced space leaks across k: the worst vector had 0.21 of its mass at k = 3 after restriction to k ≤ 2. ORTH_BLOCKS is required for coupled measurements.

## Result
- Power iteration: 9.1e4, 1.01e5, 1.06e5.
- The worst vector sits at k = 0 (0.70) and k = 1 (0.076), dofs 30–51 at low |m|.

## Why the number is not trusted
Decomposition on the worst vector (server.py, cmd 02):
- ‖P J₀ v‖ ≈ ‖P J v‖ ≈ 1.08e5.
- ‖P (J − J₀) v‖ = 1.39.

So the large number comes from the per-harmonic part, not from harmonic coupling. But in this same build the per-k checks fail: ‖(I − PJ₀)u‖_{H¹} is 1.1e5 at k = 0, 7.5e4 at k = 1 and 12.5 at k = 2 on a random vector, and 29 on 879's worst k = 0 vector. Those were 0.105, 0.0196 and 4e-3 in 877–879. The multi-k build is broken somewhere; it is not a property of the operator.

What is known so far:
- With KSET = 0,1,2 the outer bordered LU reports border 948 at k = 1, 2. The single-k builds reported border 0. Bordered LU is exact either way.
- A21/A12 nnz is 2.6M/1.7M in the multi-k build versus 0.36M/0.36M in the single-k builds. The pressure-row replacement therefore populates the off-diagonal blocks differently between the two builds. Prime suspect.
- Since 879, k = 0 is always built with exact blocks whatever RED_KSET says. That is what OOM-killed the bisection run: k = 0 plus k = 2 exact, at 6.3 GB.

## Next
Bisect the multi-k defect with k = 0 forced cheap (exact blocks only for k listed in RED_KSET), and compare the A12/A21 that the single-k and multi-k builds assemble at k = 2.

## Bisection so far (same session)
- **The blocks are identical.** At k = 2, A12 and A21 assembled by the single-k build (KSET = 2, KEX = 3, prows12) and by the multi-k build (KSET = 0,1,2, ORTH_BLOCKS, prows0 + prows12) match exactly (relative difference 0). So the defect is in the factorisation or apply path, not in block assembly. The "nnz 363612" in older logs was printed before the row replacement.
- **Exact blocks now only for k in RED_KSET** (galred.py). The bisection runs needed this, otherwise k = 0 is built exact too and the run OOMs.
- **Single-k k = 2 with RED_DLU_MMAP** (no ORTH, OPENBLAS 2 threads, chunk 512): random-vector ratio is 15.4. The 878 configuration gave about 1e-3 on random vectors. ORTH_BLOCKS is therefore not the cause.
- **The same run without MMAP OOMs at 6.3 GB.** 878's k = 2 run peaked at 4.8 GB, so the current single-k build also uses more memory than it did then.
- A mapped dense LU reproduces lu_solve exactly in a small test (500 × 500).

**Suspects still open:** the mmap path at scale, OPENBLAS 2 threads, chunk 512. The plan is to rerun with all three switched back to the 878 settings (no mmap, 1 thread, chunk 64) and then re-enable them one at a time.

## Culprit found: OPENBLAS_NUM_THREADS=2
Single-k k = 2 random-vector check, ‖(I − PJ₀)u‖_{H¹} (bis.py):

| mmap | threads | chunk | result |
|---|---|---|---|
| yes | 1 | 64 | 4.4e-7 |
| yes | 1 | 512 | 4.4e-7 |
| yes | 2 | 512 | **15.4** (reproducible) |

- The mmap'd dense LU and chunk 512 are both fine.
- Two OpenBLAS threads corrupt the result somewhere in the pipeline. Standalone dense LU, zgbtrf/zgbtrs and lu_solve on the mmap'd factor are all correct under 2 threads, so the bad kernel is elsewhere and not yet identified.
- The box default is OPENBLAS_NUM_THREADS=1. **Never override it.**
- So doc 880's 1.06e5 coupled number came from the threading bug and is void. The k = 0, 1, 2 coupled run is restarted at 1 thread.
