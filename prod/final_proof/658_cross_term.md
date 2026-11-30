# 658 — Cross term B⁻¹DA⁻¹ measured: 189; the triangular sum is 2.5× loose; what to do instead

k=1, PH+WB, dx=2, dy=0.75, W-L² throughout:
| operator | value |
|---|---|
| A⁻¹: strip box [36, 260] (handover at 200) | 67 (656, box [60,200]) |
| B⁻¹: far box [200, 1000] | 152.8 |
| cross B⁻¹DA⁻¹: strip forcing → strip solve → outflow at 200 → far solve (cross2.py) | **188.6** |
| single box [60, 1000] (the same physics, uncut) | 159.9 (certified 160.5) |

The lower-triangular bound ‖A⁻¹‖ + ‖B⁻¹‖ + ‖B⁻¹DA⁻¹‖ ≈ 409 against the true joint ≈ 160: **2.5× loose**.
The three terms are the same long wave counted three times (forced in the strip, forced beyond, and carried across).

## Use of 657 instead
657 shows feedback from x > 200 onto x < 200 is ≲ 4e-4. So the joint linear operator (disc + exterior) equals, up
to that perturbation, the FORWARD composition: solve the disc+strip model, then propagate its outflow downstream.
Hence b_joint can be measured directly by running b's model (couple_abc + block-Krylov) with the strip extended to
X1 ≈ 1000 and no conveyor, and the extension is rigorous to (1 − ρ)⁻¹ with ρ ≈ 4e-4 because the region beyond 200
does not talk back. No triangular inequality is needed.
Expected b_joint ≈ 13–17 per period (656); budget closes (621: 6.4× at 15, 3.1× at 20).

Cost: the strip is 4–5× longer; use h = 0.5–1 beyond x = 200 (k=1 envelope is smooth there; 630/638 show the
phase-factored resolution needs dx ≤ 2). This is the next run; it is the measurement that decides b.
