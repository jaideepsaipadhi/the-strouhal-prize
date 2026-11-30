# 651 — Closure defect on the true cut (box from x = 48): 17–37%. The free-Oseen linearized closure is too crude; use the wake-linearized exterior as the closure

ddtn.py with the box starting at the circle (R0 = 48, RC = 48), PH+WB, dx=2, dy=0.75, worst inflow data:
| k | free exterior → u on circle | wake defect → u on circle | relative |
|---|---|---|---|
| 1 | 1.295 | 0.217 | **17%** |
| 2 | 1.199 | 0.321 | 27% |
| 3 | 1.117 | 0.408 | 37% |
(650's 5.4% had the box starting at x = 60, 12 units downstream of the circle; that hid the near-cut part.)

## Mechanism
At x = 48 the wake-centre speed is U_b = 0.80 (0.815 at 60, 0.83 at 100). The free-Oseen linearized closure
transports perturbations at U = 1. Near the cut, a 20% speed error is a phase error of kΩ·(Δx)·(1/0.8 − 1) that
grows with k, which is exactly the trend in the table. The worst data concentrate at the contact point (48, 0),
where the Biot–Savart return is strongest. Physical perturbation data are smoother, so these are upper-ish values,
but the k-trend shows the effect is real, not a quadrature artefact.

**Consequence.** Z₁ ≳ b·0.17·θ for k = 1 alone breaks the budget for any θ ≳ 0.1 at b ≈ 15. The free-Oseen
linearization of the closure is not good enough at R = 48.

## Fix: linearize the closure around the wake
Make the closure's linear part the wake-linearized exterior operator (the certified far-field block itself,
PH+WB, extended to all angles r > R), not the free-Oseen DtN. Then
- δ = DF_true − DF_closure shrinks to the base/street mismatch: street coupling ≤ 1% (637), W-base vs true mean
  ≲ few % (×1.2 note in 627), plus FD→continuum (645–646);
- b must be recomputed by the disc solver with the new closure. The far-field resolvent enters b through the
  closure; given 621's "max(disc, exterior) up to coupling", expect b ≈ 13–16 (646 continuum far field ≈ 215 → 13/period).
Cost: the closure needs the exterior response per harmonic as a boundary-to-boundary map at r = R. That is a
dense map of size (#boundary dofs)² per k, obtainable from the far-field factorization (one solve per boundary dof,
~200 per k) — cheap.

Alternative (cheaper on the disc side): raise R. The defect scales with the local deficit (1 − U_b): 0.20 at 48,
0.14 at 200. That only buys ~1.4×, so it is not enough alone.

## Next
1. Build the wake-linearized boundary map at a vertical cut x = 48 (box geometry) as a first version; measure the
   residual defect from the street/base mismatch (expected ≤ 2–3%).
2. Hand it to the disc solver's closure rows (gal_bc.boundary_rows) in place of the free-Oseen rows for |k| ≤ 4.
