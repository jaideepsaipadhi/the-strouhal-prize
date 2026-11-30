# 652 — Residual defect of a wake-linearized closure: base sensitivity ≈ 0.5 per unit velocity error

dbase.py (k=1, box from the cut x = 48, PH, dx=2, dy=0.75): the same boundary map (inflow data at the cut →
induced velocity on the circle r = 48, worst data) built on two base flows that differ by max|ΔU_b| = 0.039
(W48_1 computed mean vs similarity wake):
‖map(W) − map(sim)‖ ≈ 0.0256 = **2.0%** of the free map (1.295).
Sensitivity: relative defect ≈ 0.51 × max|ΔU_b|.

## Residual budget for the wake-linearized closure (k=1)
| source | size | relative defect |
|---|---|---|
| base: true orbit mean vs W48_1 mean | ≤ ~5e-3 assumed (to be bounded; W solver vs gal orbit) | ≲ 0.25% |
| street (periodic part of the base, coupling harmonics) | ≤ 1% (637) | ≲ 1% |
| FD → continuum of the closure map | 645–646 transfer, relative ~ (215−158)/158 worst | covered separately by the certificate's own error |
| total (excluding FD) | | **≈ 1–1.5%** |
vs 17% for the free-Oseen closure (651). Z₁ gain ≲ b·0.015·θ ≤ 0.23 at b = 15 even at θ = 1. **Closes.**

## Open (in order)
1. A rigorous bound for |U_orbit,mean − U_W48|. Measured mismatch quantities: F_A ≈ 4e-5 at the interface (527),
   so likely ≪ 5e-3, but it needs a field-wide number in the wake out to the box end.
2. k=2–4 versions (the free defect grew with k; the base sensitivity will too, ~linearly in k).
3. Implement: boundary map per k from the far-field factorization (~200 solves per k) into gal_bc closure rows;
   recompute b.
