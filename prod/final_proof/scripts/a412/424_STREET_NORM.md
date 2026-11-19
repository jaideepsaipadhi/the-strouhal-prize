# 424 — Which norm shows the street loop is a contraction? Not a positive-weighted sup norm; a balanced weighted L² norm with G⁴

Status 2026-11-19. RUN (a412/w_perron.py; float, IND). Explicit G on a coarse W grid (K_W 2, ND 10, NE 20; 13 860 real unknowns, 11 350 active).

| quantity | value |
|---|---|
| ρ(G) | 0.311 (coarse grid; 0.34–0.35 at production grids, 423) |
| ρ(\|G\|) = best one-step gain in ANY positive-weighted sup norm (Perron) | **4.50** |
| ‖G‖₂ (unweighted) | 458 |
| ‖DGD⁻¹‖₂, D node-wise balanced (row/column 2-norm equilibration) | 3.40 |
| ‖(DGD⁻¹)²‖₂^{1/2} | 1.027 |
| ‖(DGD⁻¹)⁴‖₂^{1/4} | **0.674**  ⇒ ‖G⁴‖_D = 0.206 |
| ‖(DGD⁻¹)⁸‖₂^{1/8} | 0.491  ⇒ ‖G⁸‖_D = 3.4e-3 |

**Conclusions**
- **Positive majorants cannot work:** ρ(|G|) = 4.5 ≫ 1 while ρ(G) = 0.31. The contraction lives in cancellations (street phases, real–imaginary rotation); any Perron/Schur
  majorant argument (the 379 technique) loses it. The street proof must use a norm that keeps signs/phases.
- **A weighted L² norm does it with a few powers:** in the balanced norm ‖G⁴‖ = 0.21, so
  ‖(I − G)⁻¹‖_D ≤ (1 + ‖G‖ + ‖G²‖ + ‖G³‖)/(1 − ‖G⁴‖) ≤ (1 + 3.40 + 1.06 + 3.59)/0.794 ≈ **11.4** (‖G³‖ ≤ ‖G‖‖G²‖).
  That is a usable, finite-dimensional, certifiable bound: four applications of G = four sweeps of exact per-k solves + couplings, then one norm.
- Route for the proof: computer-assisted ‖G⁴‖ in the balanced weighted L² norm on the W discretisation (interval arithmetic on the sweeps + Galerkin tail for the
  truncation), and the analytic tail beyond x ≈ 1500 (street < 1e-8). The norm must then be related to the proof's group-A / W-weights (explicit weight conversions).
- Coarse grid caveat: ρ here 0.31 vs 0.35 at production resolution; the G⁴ gain at production resolution must be re-measured (needs the matrix-free power version).
