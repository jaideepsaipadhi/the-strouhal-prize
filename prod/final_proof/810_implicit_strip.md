# 810 — Fully implicit per-step coupling does not close the gap: the 0.5 % is a closure-model difference, not lag

floqc.py IMPL=1 (new, backup floqc.py.bak809): inside the inline predictor–corrector loop the strip is re-driven from
the *new* disc state (CN-averaged drive over the two strip substeps), Qtab and Kelvin GK are refreshed, and the
1-D edge solve is redone — i.e. disc, strip and m = 0 edge all coupled implicitly per step (PC = 3 sweeps).

Schur maps Ψ' (relative differences, implpost.py):
| h | lagged − implicit | inline(PC3) − implicit | lagged − inline(PC3) |
|---|---|---|---|
| v₁ | 5.0e-3 | 1.6e-3 | 4.1e-3 |
| v₃ | 4.7e-3 | 0.8e-3 | 5.0e-3 |

- Making the strip coupling implicit moves Ψ' by only 0.8–1.6e-3, and does not move it toward the lagged map.
- The lagged and the (now fully implicit) inline formulation stay ≈ 5e-3 apart on the amplified inputs.
- The 1-D edge solver is well resolved (N = 1500, 10 substeps per step), so the gap is not the edge grid.

So 809's reading ("both converge to the same implicit operator") is wrong. The two closures are different discrete
models of the m = 0 far-field/edge physics: the lagged one integrates the Reynolds-stress forcing and Kelvin
circulation as period records (m0run_F, CN over the period) and sets the pivot from that; the inline one sets the
pivot by Pf·(u·W) from the 1-D swirl each step. Their 0.5 % disagreement on the amplified inputs is a modelling
(discretisation-of-the-interface-condition) difference, and neither is a converged reference.

Consequence for route 2: implicitness alone cannot buy the ×15 that Z₁ needs. The remaining defect sits in how the
m = 0 interface condition at r = R is discretised. The next step is a convergence study of *that* condition: the
quantities that differ (pivot from records vs pivot from Pf·(u·W); Reynolds-stress forcing sampling) at refined
interface resolution, to find which converges and to what. Until then Z₁ is unpriced and the NK budget does not close.
