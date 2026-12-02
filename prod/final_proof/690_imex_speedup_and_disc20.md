# 690 — IMEX stepping: one factorization per run (~25× faster); the disc-20 coupled model converges

## IMEX (scripts/a412/imex.py, cpl_imex4.py)
Factor L₀ = M + (h/2)A_mean ONCE (CN for the time-mean operator, algebraic rows implicit). Put the time-periodic
part A(t) − A_mean on the right-hand side with second-order Adams–Bashforth extrapolation.
Validation on the r ≤ 12 disc (679's dense CN monodromy as reference), 8-vector block, 5 periods, 252 s:
μ = 0.952 ± 0.338i, 0.157 ± 0.228i, −0.038 ± 0.106i. **Identical to 3 digits to the 2 h dense CN run.**
Coupled disc-20 + strip: 100 s per period (was ~50 min) and reproduces the 3-block CN Ritz values of 689
(1.090 + 0.499i, 1.024 + 0.087i vs 1.087 + 0.489i, 1.022 + 0.097i).

## Disc r ≤ 20 + strip x ≥ 12, strip ω slaved for r ≤ 15 (no near-boundary ζ read-out)
The slaving radius was moved from 18 to 15: at 18 the leading mode sat on the disc's near-trace radial degree of
freedom (the ill-posed ζ read-out of 688, again).
Block Krylov, 12 vectors, 8 blocks (residual 1.5e-6, converged):
| NT | Floquet multipliers |
|---|---|
| 64 | **1.147**, **0.875**, 0.539 ± 0.528i, 0.154 ± 0.489i |
| 128 | **1.141**, 0.881, 0.537 ± 0.529i, 0.154 ± 0.490i (+ a −1.02 restart artefact of AB2) |
Time-step converged. All other multipliers are well inside the unit circle.

## Reading
The structure is now right: two real leading multipliers, then well-damped pairs. But the leading one is 1.14,
where the true linearization has the phase mode at exactly 1. **That is a 14% model defect in the phase direction,
robust to dt and to the slaving radius.** Prime suspect: the disc's outer row B at r = 20 is still the free-Oseen
outgoing-vorticity condition. That is wrong in the wake sector, where the strip carries the vorticity and the local
speed is ~0.6, not 1; it is the same mismatch 651 measured at r = 48. Fix: in the wake sector |θ| ≲ 0.4 rad at r = 20,
replace row B by matching the disc ζ to the strip ω (a two-way overlap), keeping Oseen outside the sector.
Not yet started: the Y₀ reduction by higher-precision Newton steps.
