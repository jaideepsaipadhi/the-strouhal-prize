# 689 — Disc r ≤ 20 (|m| ≤ 80) + strip from x = 16: first coupled Floquet estimate (not converged)

Build: orbit refit on GAL_R = 20, make_basis(7, 8) (n = 43), residual 1.9e-4; disc N = 6,923 (bc rows j = 19 (A), 20 (B));
strip [16, 48] × [−6, 6] (825 nodes); strip ω slaved to disc ζ for r ≤ 18 (49 nodes); exterior source and strip
Biot–Savart from r > 20 only; CN with NT = 64 per period (halved, for cost: ~25 s/step).
Three periods took ~3.5 h of wall time, including several chunks killed by the time limit.
Ritz from 3 Krylov blocks (residual 7.7e-2: NOT converged):
| μ | |μ| | disc / strip share | peak |
|---|---|---|---|
| 1.087 + 0.489i | 1.19 | 0.60 / 0.80 | x = 19, y = 0.5 |
| 1.022 + 0.097i | 1.03 | 0.52 / 0.85 | x = 24 |
| 0.082 − 0.814i | 0.82 | | |
Compared with the r ≤ 12 builds, the leading modes now have a substantial disc share and sit downstream of the
hand-over, and the near-1 mode is present. But with 3 blocks and a 8% residual these numbers do not yet separate a
spurious mode from the physical phase/slow-pair structure. Block-norm growth per period: 11.5, 0.69, 1.5 (the first
is the transient).
Status: each additional Krylov block costs ~50 min here. Convergence needs ≥ 5 blocks (as for the 12-disc runs).
