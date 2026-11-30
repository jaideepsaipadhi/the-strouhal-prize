# 655 — The exterior inside b's model (couple_abc) and what the far-field certificate must replace

couple_abc.py (the closed coupled model on which b, the slow pair and the 3.01% phase defect were measured):
disc r ≤ RO, plus a wake strip x ∈ [36, X1 = 200], |y| ≤ SY = 12, h = 0.25, W base, source −u·∇Ω_W, plus
Kelvin circulation bookkeeping and an optional far-wake conveyor (line-circulation parcels at U_c) beyond X1.
So b's exterior is: strip to x = 200 (lateral 12) + a crude conveyor. The true exterior differs by
(a) the k=1 long-wave amplification beyond x = 200 (resolvent support out to x ~ 1/ε₁ ≈ 170 × several),
(b) |y| > 12, (c) production beyond 200.

Consequence for the far-field certificates (638–646):
- They are needed to bound (true exterior) − (strip + conveyor) as a perturbation of b's model, i.e. the Z₁
  term from the strip truncation. The phase defect (3%) is measured against a reference that itself has finite
  extent, so it does NOT yet contain (a).
- The interface is therefore at the strip end x = 200 (and |y| = 12), not at r = 48 (650–653) or x = 100 (648–649).
  The 650–653 numbers stand as bounds on the near-cut wake-linearization error, but they are not the interface item.
- At x = 200: |∇Ω_W| ≈ d/b² ≈ 0.14/(0.4√200·…)² ≈ 4e-3 (≈10× smaller than at 40–60), so the norm-product loop
  gain of 649 drops ~10× but is still O(1) (~5) in that crude form.

## The clean way out
Extend the coupled model's strip to cover the far box's start and certify the far box from x = 36 with the disc's
outflow as data: i.e. make the far-field certificate (with production and W base, as in 638) the exterior of the
coupled model, replacing strip + conveyor. Then the only remaining interface is disc ↔ strip, which couple_abc
already handles jointly (Picard over the window), and b must be re-measured on the coupled model with the
certified exterior. The far-field certificate from x = 60 (648: 160.5) shows the box can start upstream at ~1% cost.
