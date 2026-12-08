# 806 — Z₁ off the phase direction: the only available proxy says the closure defect is not small

Goal (805): measure ε_rest = the model defect of E off the phase tangent, and its alignment with v₁…v₆.
No exact reference operator exists; the only alternative closure in the code is the inline m = 0 edge solve
(floqc INLINE, 767). Proxy: Δ = E_lagged − E_inline on 13 unit (D-norm) directions (dmodel.py, dmpost.py).

| h | ‖Δh‖ | ‖Δh‖/‖E h‖ | (Σσᵢ²(vᵢ·Δh)²)^{1/2} |
|---|---|---|---|
| v₁ | 9.57 | 0.13 | 54.1 |
| v₂ | 1.32 | 0.016 | 25.4 |
| v₃ | 17.0 | 0.13 | 12.9 |
| v₄ | 4.21 | 0.10 | 44.2 |
| v₅ | 11.4 | 0.38 | 56.1 |
| v₆ | 4.42 | 0.27 | 6.7 |
| E 0.792 / 0.584 / −0.738 / 0.176 | 0.002 / 0.024 / 0.25 / 0.34 | 0.002–0.25 | 0.05–0.96 |
| random ×3 | 0.38–0.47 | 0.92–0.98 | 0.57–0.82 |

Reading:
- The two closures disagree at O(10–100 %) of ‖Eh‖ on most inputs, and by O(10) in absolute D-norm on the amplified
  inputs v₁…v₅. If the true defect were of this size, ‖A·Δ‖ ≥ 56 and Z₁ ≫ 1.
- But 767–782 found the inline closure *less* accurate than the lagged one (the lagged closure with CN forcing is the
  best available; inline variants were unstable or worse). So Δ here mostly measures the inline model's own error,
  and is an upper-bound-type proxy, not ε_rest.
- What it does show: the "3.6 %" closure defect of 782 is a statement along ẏ, not a uniform operator bound. Off the
  phase tangent the m = 0 edge closure is a genuinely uncertain piece of the model, and the amplified inputs v₁…v₅
  are exactly the large-scale, m = 0-heavy fields that drive it.

Status: Z₁ is now the binding unknown. Y (α_r ≈ 0.03) and Z₂ (α₂ ≈ 10–12) are estimated; Z₁ cannot be priced
until there is a reference for the m = 0 edge closure better than both models (e.g. a converged-resolution run of the
edge strip, or an a-posteriori bound on the closure defect as an operator, as 782 did for ẏ only).
