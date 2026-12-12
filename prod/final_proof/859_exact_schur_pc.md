# 859 — Reduced-basis PC with exact interface Schur and exact-mean blocks: k = 5 block solved to 1.5e-6 in 100 GMRES its (f64)

This continues 858. Test: GMRES(100) on J₀ restricted to harmonic k = 5 (the worst harmonic in 852), reduced basis m0 = 16, n = 40, s = 1.2, N = 203,330 (red_pc3.py).

| PC variant | true relative residual @100 |
|---|---|
| galred default (bm = 1 blocks, SGS) | 5.7e-1 |
| + probed exact-mean outer blocks A22/A12 (858) | 1.9e-1 |
| + **exact interface Schur complement** instead of SGS (RED_SCHUR) | 1.2e-2 |
| + inner band bm = 6 | 6.1e-3 |
| + probed exact-mean interface columns of A21 (probe21.py, 579 probes) | 4.6e-3 |
| **same, factors in f64** (no RED_PC_F32 / RED_BAND_F32) | **1.5e-6** |

Implementation notes:
- **Schur step.** A12 touches only 628 outer columns, from 579 inner rows near r = 8. So S = A22 − A21 A11⁻¹ A12 differs from A22 only inside the band. It costs 628 sparse solves per k, and then S is band-factored in place of A22 (galred: RED_SCHUR=1).
- **A21 probing.** It is affine in k, so only k = 0, 1, 2 are stored (RED_PROBE_DIR, A21_0{0,1,2}.npz).
- **f32 was the floor.** The f32 band LU of the outer Schur block costs about 3 decades. The block is apparently ill-conditioned enough that single precision limits the PC.

## Memory (the remaining blocker)
f64 per k is about 0.55 GB of factors: band 9,910 × (2·885 + 885 + 1) × 16 B ≈ 0.42 GB, plus inner LU and couplings. RSS grows about 0.2 GB per k beyond that (unexplained, 858). All 11 harmonics need about 6–8 GB on top of the about 1.5 GB base, against a 6.3 GB cgroup. Disk has 2.5 GB free, so mmap-backed band factors (4.6 GB) don't fit either.

Ways out:
1. **A ≥ 16 GB machine.** This PC then runs as is, for all k.
2. On this box:
   - free disk, so the band factors can be memory-mapped from files;
   - shrink the outer band: kl = 885 comes from up to 114 columns per dof times an 8-dof radial reach. Per-element (not union) column sets, or a smaller n, would cut it, at some cost in projection loss (858 table);
   - mixed precision: f32 factors plus one f64 refinement step per apply. That needs A in f64 (about 0.25 GB per k), so it probably does not fit either.

Not yet measured: the **k-coupled** full J with this k-diagonal PC (852 put the k-coupling defect at 0.2–0.8 on the bad directions), and the Γ-coupled DF_true. Both need all k built.
