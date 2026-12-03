# 724 — W's far residual (x ≥ 100) is harmless for the disc: induced velocity on r = 48 ≤ 1.5e-7 (mean), ≤ 8e-9 (street)

723 flagged ‖R_f‖_W ≈ 1.2e-3 (x ≥ 100), i.e. ~30× larger than 660's working assumption. If it were pushed through the k = 1 norm bound ‖B₁⁻¹‖ ≈ 215–415,
it would give a far error ~0.3 and break 661's contraction. That route is a worst case. The actual far response to this residual is transport:
the far operator at x ≥ 100 is advection at U ≈ 1 plus weak diffusion and production, and both the mean residual and the street residual
(demodulated, forcing in phase with the street) accumulate along x without cancellation or growth beyond their sum.
farmean.py / farstreet.py: accumulated error δω(x,y) = ∫_{cut}^x r dx′ (street: with the phase e^{ikΦ₁} restored), then its Biot–Savart velocity at
73 points on r = 48.
| part | cut | max |r| | max accumulated δω | weighted far error (‖·‖_W) | induced |u| on r = 48 |
|---|---|---|---|---|---|
| mean (k=0) | 100 | 3.4e-6 | 1.1e-5 | ≈ 0.02 (L² 6.8e-4 × weight ~30) | **1.5e-7** |
| mean | 200 | 3.4e-6 | 4.9e-6 | ≈ 0.01 | 1.9e-8 |
| k=1 | 100 | — | 1.1e-6 | — | **8.0e-9** |
| k=1 | 200 | — | 1.4e-6 | — | 6.1e-9 |
| k=2 | 100 | — | 1.6e-7 | — | 7e-11 |
Reading:
- The far error is ≈ 0.01–0.02 in W-L², which is exactly 660's working size: the contraction holds (661: 61r² ≈ 0.02).
- Near effect: an induced velocity ≲ 1.5e-7 on the cut circle acts like a closure mismatch. With glue2's scaling, U‖u_c‖ over an annulus of area ~1.2e3
  is ~5e-6. **Negligible against Y.**
- **So the cut can sit at x = 100:** strip residual 9e-6 (723) enters through b; the exterior contributes ≲ 5e-6.
  **Y ≈ 1.5e-5 (disc) + 2.6e-5 (gluing) + 0.9e-5 (strip 48–100) + ≲ 0.5e-5 (exterior) ≈ 5.5e-5 < 6.6e-5.**
Caveat (for the rigorous version): the transport accumulation is a model of B⁻¹ applied to the residual, not the certified operator. The rigorous step is one
far solve, B⁻¹R_f, with the certified far solver of 638–646 (a posteriori, a single right-hand side), in place of the norm bound 215·‖R_f‖.
