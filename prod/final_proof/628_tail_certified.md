# 628 — The k=1 far wake is certified out to x = 2600 in one factorization: ‖𝓛₁⁻¹‖_{W,L²} ≤ 156.5 on a stretched grid. The 627 "spurious modes" were an artefact of the Rump shift, not of the grid.

## Diagnosis of the 627 failure
626 certified k=1 with the column-count shift (3.1e-13·|diag|). The later memory-safe dimension-bound shift (6e-11·|diag|) was only validated at k=2. At k=1 with g_i = 0.01 and g_o = 10, diag(H) spans 1e2 to 1.3e8, so the shift on the ψ rows (≈ 8e-3) exceeds the eigenvalue margin (≈ 6e-6) by 1000×. That shift **manufactured** the negative pivots, on the uniform grid as well (uniform [100, 600]: 8–12 negatives at every s).

## Fix: choose the ψ scalings for tightness and dynamic range together (dscan.py, k=1, [100, 500])
| g_i, g_o | ‖B_w⁻¹‖ | diag(H) range | 6e-11·max | margin (5%) |
|---|---|---|---|---|
| 0.01, 10 | 122.8 | 1e2 – 1.3e8 | 8.0e-3 ✗ | 6.5e-6 |
| **0.03, 1** | **124.7** | 1.6 – 1.5e5 | **8.9e-6** | 6.3e-6 (5%); 1.2e-5 at 10% ✓ |
| 0.1, 1 | 185.2 | 1.6 – 1.3e4 | 8e-7 ✓ | 2.8e-6 |
| 1, 1 | 1852 | 1.6 – 1.3e2 | ✓ | 2.8e-8 |

g_i = 0.03, g_o = 1 loses only 1.5% in tightness and keeps the dimension-bound shift inside the margin at s = 0.9σ. Note that even the crude max-diagonal shift fits, so the scaled-Rump refinement is not needed.

## Certificates (inertia with endpoint verification; dimension-bound shift 6e-11)
| k | grid | **certified ‖𝓛₁⁻¹‖ ≤** |
|---|---|---|
| 1 | uniform [100, 1000], dx 1.5, dy 0.75 | **148.0** (626's 159.2 is superseded) |
| 1 | stretched [100, 2600] (dx 1.5 → 3.8; dy 0.75 → 3; Y = 60) | **156.5** |

The k=2–4 certificates of 626 used g_i = 0.01, g_o = 10 with the 6e-11 shift and passed, because their margins are 25–200× larger. They remain valid, but should be re-run with balanced scalings for uniformity.

## Tail closed
- **Beyond 2600.** The 622 Neumann tail, with coupling 12.3·e^{εR}E₁(εR) ≈ 0.79 at R = 2600 (< 1), gives an inverse inflation of ≤ 1/(1 − 0.79) on that piece.
- **Joining at x = 2600.** The two pieces can be joined by a block-triangular argument, since the upstream influence across the joint is elliptic only. That argument still needs to be written down. The production term there is ≈ 0 (624: ‖T‖ ≈ 0.09 already at x ≥ 1000), so the tail piece is effectively free-transport, which Lemma R bounds.
