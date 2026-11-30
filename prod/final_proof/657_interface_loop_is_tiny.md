# 657 — The actual interface loop gain is 1e-4 to 2e-3: the coupled exterior is effectively block lower-triangular

loop200.py: the full loop as an operator, no norm products.
strip box [36, XC] (W base, PH, transport + its own production) → its outflow envelope at XC−60 as inflow to the
far box [XC, XE] → far solve (with production) → physical ω_F → Biot–Savart velocity at strip nodes |y| ≤ 12,
x < XC−60 → production −u·∇Ω_W there → strip solve. Power iteration (12 its, converged to 4 digits):
| k | cut XC (handover at XC−60) | far box end | loop spectral radius |
|---|---|---|---|
| 1 | 260 (200) | 1000 | **4.2e-4** |
| 1 | 160 (100) | 1000 | **2.0e-3** |
| 2 | 260 (200) | 600 | **1.1e-4** |

649's norm-product estimate (g ~ 5–20) was off by 3–4 orders. The reason: the far field's response to the strip's
outflow is the downstream long wave. Its Biot–Savart return to the region where ∇Ω_W is large is tiny, and the
worst-case factors in the product never align.

## Consequence
Feedback from the far field onto the near field is negligible. The joint exterior operator is block lower-triangular
up to a 1e-3 perturbation:
‖𝓛_joint⁻¹‖ ≤ (1 − ρ)⁻¹·(‖A⁻¹‖ + ‖B⁻¹‖ + ‖B⁻¹ D A⁻¹‖), ρ ≲ 2e-3,
with A = near block (disc + strip), B = far box, D = strip outflow → far inflow. (ρ here is the spectral radius;
the rigorous version needs a norm of a power of the loop, i.e. one more power-iteration on L², L³ — cheap.)
The cross term ‖B⁻¹DA⁻¹‖ is the genuine "near forcing excites far long waves" channel. It must be measured as a
composite operator (forward solves: near, then far), not as a product. For scale, infl.py: a one-cell-wide inflow
column at x = 200 (unit W-L²) → far ω of W-L² norm 12.8 (k=1); a smooth strip outflow carries only a fraction
√(h/L) ~ 0.1–0.3 of the strip norm in one column.

## Status of item 6 after 638–657
- far field k=1–4: certified (discrete), continuum ≲ 215/58/22/12 (646, 642);
- interface: feedback negligible (this doc); the remaining number is the composite cross term ‖B⁻¹DA⁻¹‖, measured
  by forward solves through the disc+strip model and then the far box;
- explicit-constant items: 636 transit constants; 645–646 commutators; production-transfer bound.
