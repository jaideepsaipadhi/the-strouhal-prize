# 477 — W's error floor was the street-harmonic truncation KW = 3, not η

## Separating the error sources

All runs start from the same gal (latfix Fg2), with EM = 8 unless stated. Relative max|ΔW| (wcmpW.py):

| comparison | x = 85 k=0 | 85 k=1 | 150 k=1 | 300 k=1 |
|---|---|---|---|---|
| NE 40 vs NE 56 (KW = 2) | 2.3e-6 | 5.5e-6 | 3.8e-5 | — |
| NE 56: EM 8 linear vs EM 12 sinh (KW = 2) | 3.6e-5 | 9.9e-5 | 6.1e-4 | 9.1e-4 |
| KW 2 vs 3 | 1.3e-2 | 1.2e-2 | 7.7e-3 | 1.0e-2 |
| KW 3 vs 4 | 8.4e-4 | 2.0e-3 | 7.6e-4 | 9.3e-4 |
| KW 4 vs 6 | 1.3e-4 | 1.8e-4 | 4.8e-5 | 5.9e-5 |

**Reading.**
- η resolution is converged at NE = 40 to about 1e-5.
- The lateral extent is irrelevant at about 1e-4, now that the 475 fix is in.
- The KW = 3 vs 4 difference of 2e-3 was the "floor" of 476. 476's attribution of it to η was wrong: those comparisons all mixed in KW = 3.
- Truncation decays geometrically, with q ≈ 0.1–0.16 per harmonic, roughly the ratio |a₂/a₁| ≈ 0.19 entering quadratically through the triads.
- **KW = 6 has error ≈ 1e-5.** Estimate: d(4→6)·q²/(1−q).

## Code

- **w_s3 LU32 = 1:** single-precision street LUs with iterative refinement in double. Validated: identical to double at 1e-14. This halves the LU memory.
- **gc between outer iterations.**
- **Lean W process:** no gal core is loaded when INFLOW and OMEGA are given.
- **couple3.sh:** three-stage couple. The prep, W and post stages run in separate processes, so the gal core and W are never resident together.
- With these changes, NE = 56 / KW = 2 and NE = 40 / KW = 6 fit under 7.6 GB. KW = 6 in double precision ran out of memory.

## Next

Re-run the coupled loop with KW = 6, LU32 = 1, via couple3.sh. gal already carries K = 10, and the lift stays at KW = 3, which is fine because gal carries the remainder. Then:
- the fixed-point Ω shift;
- the gal–W overlap at the 1e-5 level, which should now reflect true agreement;
- the residual estimator.
