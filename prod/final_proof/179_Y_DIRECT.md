# 179 — Option (A): direct measurement of y_b with the real mean-flow core at R_D = 100 (v29)

Script: scripts/y_direct.py. Logs: y_direct_coarse.log (0.06/96), y_direct_fine.log (0.03/192), y_direct_layouts.log, y_direct_2dborder.log, r3_loss_direct.log.
Mean flow: db_meanflow.py 100 {0.06/96, 0.03/192} (pol_k16 time-mean, Ω = 0.44144).

## 1. What is measured [method; FLOAT, IND]
- **Core:** the per-harmonic linearisation about the real time-mean flow on 1 < r < 100. It uses the ψ-ω log-polar FD of 115/135 (lr_near.Jac), with Dirichlet (ψ = ψ_r = 0) at both ends.
- **Data:** L² velocity data supported in r ≤ ρ_b = 34.7, entering as D^T y.
- **Operator:** E_{c→e}y = L(∇^⊥(χ₁ψ)) − χ₁f with pressure χ₁p, where χ₁ = 1 on r ≤ 37 and has a log-smoothstep to 0 at 50. Its curl is the vorticity-row residual of the cut stream function, r_E = S_ω(χ₁ψ) − D^T y (referee-verified: J12 = I, Thom terms, adjoint). The pressure is absent from the curl.
- **Norm:** y_b^sol := ‖P_D E‖ = (r_E^H(D^TD)^{−1}r_E)^{½}. This is the Helmholtz projection on the annulus 1 < r < 100 with φ = 0 at both ends. It is not the whole-plane Leray projector, and at k = 0 it drops the log r mode.
- **CAVEAT (referee (2)): y^sol is the right quantity only where E enters through a gradient-annihilating inverse.**
  - Whole-plane Oseen X̂(∇g) = 0 holds.
  - For the bordered X₀ (k = 0), gradient annihilation is NOT shown.
  - 116-1's ζ words (m = 1) use ‖Y‖_{Y_e}, and Y_e is not established as a gradient quotient (103 shows gradient elimination only inside D).
  - Where the full norm applies: y^full ≤ y^sol + (gradient part) ≤ y^sol + 2.34 (174-A potential bound, k ≥ 120 regime). Deciding which norm applies (making Y_e a gradient quotient, or re-deriving 116's ζ₁ and M-moment fix) is OPEN.
- **Data class (referee (3)):** L² data supported in r ≤ 34.7. 154's Y_c is H⁻¹(D₂), which has a larger unit ball, so y is biased LOW by an unmeasured factor, and ring-supported data are excluded. OPEN.
- **Sanity checks:**
  - No cut (χ₁ ≡ 1): y = 3.9e-14.
  - A wider ring lowers y, as it should.
  - Grid refinement changes y by < 3 % for k ≥ 2 and by 7 % at k = 0 (two grids only). Lanczos approaches the sup from below.

## 2. Results (S₁ = [37, 50], fine grid; coarse grid in brackets)
| k | 0 | 1 raw | **1 bordered (Ω col / phase row)** | 2 | 4 | 8 | 16 | 32 | 56 | 120 |
|---|---|---|---|---|---|---|---|---|---|---|
| y_b | 8.03 (8.62) | 53.9 (7.4) | **14.4 (13.5)** | 0.83 | 0.71 | 0.70 | 0.69 | 0.69 | 0.69 | 0.69 |
| ‖C_k‖ (core data) | 219 | 2451 | 426 | 29.0 | 8.9 | 2.5 | 0.77 | 0.23 | 0.09 | 0.029 |

Wider rings (fine grid; k = 0 / 1b / 2 / 16):
- [37, 70]: 2.79 / 11.5 / 0.46 / 0.39
- [40, 95]: 2.44 / 11.5 / 0.29 / 0.25

**Readings.**
- **k ≥ 2:** y_b ≈ 0.69–0.83. That is **O(1), close to the old 0.736**. The Schur proxy's 11.5–130 (178) and 174-A's 2.34 were dominated by the gradient part, which the exterior inverse annihilates.
- **k = 0:** y ≈ 8. The steady wake crosses the ring. A wider S₁ gives 2.4–2.8.
- **k = 1:** raw 54 but grid-unstable (the mean-flow eigenvalue −0.0054 + 0.4395i sits 0.006 from iΩ). With the Ω phase border, **≥ 14.4 (13.5 → 14.4 on two grids; undetermined above)**, and about 11.5 at wider rings.
  - The phase border does not deflate the eigenpair.
  - A crude 2-D border gave 31.5 (conditioning not computed), so it is not discarded, only unresolved.
  - Ω = 0.44144 here. The production Ω ≈ 0.4365 is closer to the eigenvalue, so y₁ may grow.

## 3. Consequences
- **The new gap is real: ≥ ×28 at this Ω, with L² data and the solenoidal norm (not ×10³ at that level; larger if the full norm or H⁻¹ data apply).** The R3 loss (r3_loss_direct.log) relative to 138's 0.42 is:
  - k = 1 (y 14.4): ×28;
  - k = 0 (y 8): ×10.5;
  - k ≥ 2: ×0.8–0.9 (no loss).
- **The core band is set by k = 1.** 161's Y_core must shrink by about ×28 (or ×19 with a wider S₁), IND. The k = 0 band belongs to the X₀ exterior architecture (154), where y₀ ≈ 8 (2.8 wide) enters its own budget.
- **Lever:** the k = 1 value is the resonant mode. The planned 2-D (phase + amplitude) border of 137/154, when properly built (item 21/22), is the natural fix. So is a wider S₁ for k = 0.

**Items 9 / 11.**
- Directly measured y(k ≥ 120) = 0.69. So G_b ≤ 4.75·((1.69)(1.2) + 1.07) ≈ 15 ≪ G_core, and the band's R3 loss equals the old one (no loss).
- The ζ(k ≥ 120) majorant ρ_R·x·y with the proxy x ≈ b_S1 + cw_S1 ≈ 5 (178's rc_ring_layout, k ≥ 16) is ≈ 0.2·5·0.69 = 0.69. That is still > 0.5, but it now depends only on x (the exterior→core block), which this FD core cannot measure. It is the same kind of measurement for the exterior side.

## Status
| item | status |
|---|---|
| y_b direct (real mean-flow core, R_D = 100, solenoidal norm) | **MEASURED (IND)**: 0.69–0.83 for k ≥ 2; 8.0 (k = 0); 14.4 (k = 1 bordered) |
| New gap (138/161's y) | **SIZED (IND, lower estimate)**: 161 Y_core ≥ ×1/28 (k = 1 resonance-limited), conditional on the norm question (solenoidal vs full, L² vs H⁻¹) |
| 9 | **OPEN**: y^sol(k = 120) = 0.69 (plateau k = 16…120, IND) settles G_b; ζ(k ≥ 120) majorant 0.69 > 0.5 with proxy x, so a direct x measurement is needed |
| 11 | **OPEN**: as 9 |
| NEW | direct x_b (ext→core) measurement; k = 1 two-dimensional border (137); the norm question (Y_e a gradient quotient? H⁻¹ data) |

## Referee (2026-09-29)
- (1) ACCEPT: r_E and the adjoint are verified; the 0.69 plateau is the iΩk commutator term.
- (2), (3), (4), (5): AMEND.
- (6): REJECT the closures. Items 9 and 11 stay OPEN.
- All applied.
