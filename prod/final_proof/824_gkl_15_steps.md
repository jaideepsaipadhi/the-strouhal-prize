# 824 — GKL at 15 steps: the tail is a cluster near 26–28; split budget 0.24 vs 0.28

Ritz values (step 15): 665.8, 327.5, 282.5, 152.0, 88.7, 44.4, 38.7, **27.6, 26.1, 22.6**, 19.4, 14.1, …; β₁₅ = 11.5.
Residual bounds β·|e_k component| for σ₈–σ₁₀: 1.3, 5.2, 7.6. So a true singular value lies in [26.3, 28.9]. σ₉ is still moving, but by less each step (σ₉: 11.2 → 18.5 → 20.6 → 23.6 → 25.2 → 26.1).

Reading: σ₈ and σ₉ form a near-degenerate pair at about 27. Nothing beyond σ₇ is heading toward the 33.6 break-even.

Split budget with v1–v7 exact (√Σ(σ_i‖H_i‖)² = 337) and tail σ_tail = 28.9 (top of the σ₈ interval):
  Z₂_A ≤ 1.06·√(337² + (28.9·60.9)²) ≈ 1900 → **2·Y_A·Z₂_A ≈ 0.24 vs 0.28 (margin 1.16).**

Improving the margin: Hessian Lanczos on the converged pair v8 and v9 (expected σ‖H‖ ≈ 27·0.8 ≈ 22 each). The tail then becomes σ₁₀ ≈ 23 or less. That gives Z₂_A ≈ 1.06·√(339² + 23²·60.9²) ≈ 1530 and a budget of about 0.19 (margin about 1.45).

Not certified: "no missed singular value above 33.6". Each GKL step supports this a little more, but no step proves it. A rigorous version needs either an a-priori bound on ‖(I − P₇)A‖ or an interval method on the discretised A.
