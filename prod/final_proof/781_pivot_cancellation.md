# 781 — Why velocity and vorticity disagree on the Ψ phase test: the edge pivot is a small difference of two large numbers

Ψ's output (psi_fwd on ẏ(0), no WSMOOTH) against the unconstrained fit ẏ(T), per m. Pivot p = ψ(R) dof,
s·y = elimination part, q = y_p − s·y = row-A data:

| m | pivot Ψ | pivot exact | s·y Ψ | s·y exact | q Ψ | q exact |
|---|---|---|---|---|---|---|
| 0 | 0 | 8.0e-3 | 0 | 0 | 0 | 8.0e-3 |
| 1 | −1.27e-2 | +3.4e-3 | 9.57e-2 | 1.135e-1 | 1.083e-1 | 1.101e-1 |
| 2 | 3.17e-2 | 3.3e-3 | 8.46e-2 | 5.60e-2 | 5.29e-2 | 5.27e-2 |
| 3 | 1.33e-2 | 3.2e-3 | 4.75e-2 | 3.65e-2 | 3.43e-2 | 3.33e-2 |
| 5 | −7.1e-3 | 3.0e-3 | 1.17e-2 | 2.04e-2 | 1.87e-2 | 1.74e-2 |

Readings.
1. The row-A data q, supplied by the exterior, match the exact values to 1.6–7 %, consistent with 764's Q-table
   check. The pivot ψ(R) = s·y + q is a difference of two terms ≈ 30× larger than itself (m = 1: 0.11 − 0.11 →
   0.003). So any percent-level error in either term becomes an O(1) error in ψ(R). This is 576's "Dirichlet ψ(R)
   is badly conditioned" observation, seen from the inside.
2. The m = 0 pivot of Ψ's output is 0 while the exact value is 8.0e-3. psi_fwd returns the disc state before the
   final edge-table value A0(T) is written back into the m = 0 pivot. Any output-side comparison of m = 0 near R
   must reinsert A0(T).
3. Consequence for the metrics. Vorticity is blind to the harmonic (r^m) content that the pivot/row-A split
   carries, so 766's 3.6 % vorticity defect measures the dynamics. A velocity defect measures the dynamics
   **plus** this ill-conditioned harmonic split, hence the 45–55 % in 780b. 589's 1.5 % velocity defect compared
   like with like, both pivots coming from the same Robin form. So the two numbers really are not comparable,
   and 780b's withdrawal stands.

Bottom line for the coupled linearization: vorticity-level phase defect ≈ 3.6 % over a period, with E's phase
multiplier near 1 (0.9956 in the best closure, 767). The harmonic part should be judged through q (row-A data,
well conditioned: 1.6–7 %), never through ψ(R).

Next: rerun the m = 0 closure comparisons of 767–778 with the phase-mode defect measured in vorticity plus q, the
well-conditioned pair, so that every variant is scored on the same honest scale. Then pick the closure.
