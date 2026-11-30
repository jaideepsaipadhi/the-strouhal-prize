# 662 — Far→near feedback as an operator norm: ‖L‖_W = 0.028 (cut 200), 0.037 (cut 100)

loopnorm.py: power iteration on L*L with the explicit adjoint chain (strip solve*, production*, Biot–Savart
kernelᵀ, far solve*, inflow embedding*), W-weighted strip norm, k=1, PH+WB, dx=2, dy=0.75:
| handover | spectral radius (657) | operator norm ‖L‖_W |
|---|---|---|
| x = 200 | 4.2e-4 | **2.76e-2** |
| x = 100 | 2.0e-3 | **3.74e-2** |
L is strongly non-normal (norm/radius ≈ 20–65), as expected for a transport chain. The norm is what a Neumann
argument needs: (1 − ‖L‖)⁻¹ ≤ 1.04.

Effect on 660's budget: b_n·(1 − ‖L‖)⁻¹ ≈ 9.4; the feedback Z₁ entry ≲ ‖L‖ ≈ 0.04 (was 0.02).
Z₁ ≈ 0.02 + 0.235 + 0.04 ≈ 0.30, (1 − Z₁)² ≈ 0.49, 2Y₀bZ₂ ≈ 0.035: **margin ≈ 14×.**
