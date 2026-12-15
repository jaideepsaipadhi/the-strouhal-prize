# 878 — Exact per-harmonic block at k = 2: ‖I − P J₀‖_{H¹} = 4.06e-3

## What was done
- **Exact pressure-harmonic rows at k = 1, 2 in one adjoint pass.** rowT12.py (h_multi with KS = (1, 2)) does 1,240 adjoints (~70 min on 2 processes) and writes probe/prows12_p{0,1}.pkl. The k = 1 rows agree with 877's rows to 7e-18. The k = 2 rows match forward jac_action (TESTMULTI).
- **Exact inner A11/A21 at k = 2.** probeA11k.py (KK = 2), 3,700 coloured probes, ~1.8 h.
- **galred.py.** Exact blocks are used for 1 ≤ k ≤ RED_KEX. Rows and A11/A21 are taken affinely in k from the k = 1, 2 data. P_sym is now built per k.

## Two defects found and fixed on the way (blkchk.py: assembled block vs Wᴴ J₀ W on the worst vector)
1. **Over-trimming A11 (k = 2 gave 21).** The block defect was 0.5% relative, all of it in inner rows. I had trimmed A11_02 at 1e-10·max ≈ 1 (absolute). Those entries matter.
   - Raw A11: defect 6e-5. Threshold 1e-4 absolute (8.4M nnz): defect 6.7e-7.
2. **Single-precision floor (k = 2 gave 0.12–0.15).** Fixed with exact A11.
   - Exact A11 has 931 nnz/row, so splu fill stalls (> 45 min). RED_A11_DENSE now uses a dense complex64 LU (0.7 GB).
   - That LU alone has a rounding floor of ~0.1 in the H¹ norm.
   - Fix: 2 steps of iterative refinement against the exact complex128 sparse A11, with transposes handled the same way. On the c64 worst vector this gives 8.4e-5.
   - A complex128 dense LU (1.4 GB) does not fit in memory alongside the rest.

## Result (power iteration in the H¹ metric, J₀ restricted to harmonic 2)

| P at k = 2 | ‖I − PJ₀‖_{H¹} |
|---|---|
| exact rows + A11 trimmed at ≈ 1 | 21.0 |
| + A11 trimmed at 1e-4, dense c64 LU | ≈ 0.15 (not converged; precision floor) |
| **+ iterative refinement (c128 residual)** | **4.06e-3** (iterations: 4.012e-3, 4.053e-3, 4.060e-3) |

Together with 877 (k = 1: 0.0196), the per-harmonic block is now exact in the proof norm at k = 1 and k = 2.

## Cost and memory
- Per k: dense inner LU 0.7 GB, plus 1.2 GB LU total, plus sparse c128 A11 0.15 GB. PC build ~12 min per k.
- All k at once does not fit in this box's 6.3 GB.

## Next
- k ≥ 3 by affine extrapolation from k = 1, 2.
- k = 0 needs its own rows (the h_multi k = 0 branch is still wrong).
- After that: the k-coupled true J.
