# 879 — Exact per-harmonic block at k = 0: ‖I − P J₀‖_{H¹} = 0.105

## Complex rows at k = 0
At k = 0 the coefficient c₀ is constrained to be real-symmetric. A real adjoint therefore only sees Re(wᴴ(J₀c)₀), which is why 877's h_multi dropped the imaginary part.

The fix is a second adjoint with input i·w at k = 0 only, giving h₀ = h(w) − i·h(iw). The check against forward jac_action at k = 0, 1, 2 now matches to 12 digits (6664.2076 + 3697.1959i both ways).

Rows: rowT0.py does 1,240 rows at 2 adjoints each (~1.8 h). Inner A11/A21 at k = 0: probeA11k.py with KK = 0 (~1.8 h), trimmed at 1e-4 (8.4M nnz).

## P_sym at k = 0
At k = 0, P_S∘make_real is only real-linear. The row fix needs the projector onto the complex span of the symmetric subspace, which is the parity part: 2 × the complex-linear part, T(W) − i·T(iW).
- The first attempt used P_sym = I. It left about 110 rows identically zero (W directions with no symmetric component at k = 0), so the Schur complement had NaNs.

## Result
- Power iteration (H¹ metric, J₀ restricted to k = 0) converged: 0.1049, 0.1054, 0.1054.
- On the worst vector, the assembled block reproduces Wᴴ J₀ W to 1.4e-6 relative (blkchk.py; raw untrimmed A11 gives 1.8e-6, so trimming is not the cause).
- So the residual 0.105 is a ~1e-6 block defect amplified by roughly 1e5 through A₀⁻¹. At k = 2 the amplification was about 70.
- The defect sits in inner rows at dofs 13–17 and 92–96 (near the wall and the inner/outer interface). These are not the pressure dofs.

| k | ‖I − PJ₀‖_{H¹} |
|---|---|
| 0 | 0.105 |
| 1 | 0.0196 (877) |
| 2 | 4.06e-3 (878) |

## Cost
At k = 0 every A12 column is touched (dense adjoint rows), so the exact Schur build takes about 75 min with 64-column chunks. Bigger chunks should cut this.
