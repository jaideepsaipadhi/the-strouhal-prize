# 499 — whole-domain refinement fits; Y(radial) ≈ 3e-5

## Engineering, continued
1. **The OseenPC zone build goes straight from gal_jac's compact dense blocks into BlockTriLU.** There is no CSR intermediate; equilibration is done blockwise; blocks are popped as they are consumed. Matches SuperLU to 4e-10.
2. **Out-of-core factors** (`GAL_PC_MMAP=dir`).
   - Each block's factor is streamed to a file as it is produced and then mapped read-only.
   - The pages are clean and file-backed, so the kernel can drop them under pressure: they no longer count as OOM-able memory.
   - Disk reads run at 1.8 GB/s direct and faster from page cache, so the 4.4 GB of f32 factors cost about 2–3 s per apply.
   - The file is unlinked when the PC is rebuilt.

With both, `G8:2:24:3:48:4, Z~12:48` (35 elements, n = 649k, LU nnz 5e8) builds in 211 s and runs at RSS about 6.2 GB, including the mapped pages. Before, it was OOM-killed at about 5.8 GB of anonymous memory.

## Solve
From Lz8 (prolonged): |R| went 0.123 → 1.18e-2 → 8.8e-5. Newton is converging; it 3 is in progress.

## Residual estimate on the |R| = 8.8e-5 checkpoint, r < 99 (499_yest_Lz9.txt)
- **Y (radial part) ≈ 3.2e-5**, against 1.6e-3 for Lg6. That is 50× lower and inside the 1e-4 NK target of 494 §3.
- The largest terms are [10, 12] and [12, 14] (η ≈ 1.4e-5) and the node at r = 12 (η_Γ = 5.8e-6). That is the **zone edge**: |m| ≤ 48 inside r < 12 is too few for the street at r ≈ 10–12.
- All elements beyond 14 have η ≤ 6.4e-6.

## Next
- Move the zone edge to 8 (Z~8:48) and converge to tol.
- Add the θ/t tail term to the estimator.
- Then build the rigorous version of the estimator: interval-evaluated r_ω per element, with an explicit interpolation constant.
