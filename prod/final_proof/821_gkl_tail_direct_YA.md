# 821 — GKL tail kills σ₁₁ ≈ 3; direct Y_A = 1.46·Y₀ buys back a factor 2.75; Z₂_A is now the whole question

**GKL on A (10 steps, Ritz):** 665.8, 327.5, 282.5, 152.0, 88.7, 43.5, 38.4, 23.4, 11.2; β₁₀ = 17.
The tail decays slowly. The σ_{k+1} ≈ 3 used in 820 is not supported; honest values are σ₇ ≈ 38, σ₁₁ ≲ 17.

**Direct Y side (yA.py):** ‖A r‖_D / ‖r‖_D = 1.8463e-2 / 1.2621e-2 = **1.463** (vs 4.03 assumed in 820).
Y_A = 1.463 · 4.1e-5 · 1.06 = 6.36e-5. Closure needs Z₂_A < 0.28 / (2·6.36e-5) ≈ **2200**.

**Z₂_A bounds:**
- Lower (direct, z2A.py forward solve at the Z₂⁰ maximiser): ‖A D²[h,h]‖ = 94.7 (D²: 60.9). Ratio 1.55 — A barely amplifies the worst Hessian direction.
- Split, with Hessian Lanczos on v1–v6 (combined 340) and tail σ₇ Z₂⁰ = 38.4·60.9 = 2339: orthogonal sum √(340² + 2339²) ≈ 2364 → budget 0.32 vs 0.28. **Fails by 1.14.**
- Old 820 estimate (σ₁₁=3) with new Y_A: 0.090 — not valid, listed only for comparison.

**Status.** The split bound misses by 14%, entirely through the tail term σ₇·Z₂⁰, which assumes the worst Hessian output lines up with v7. The one direct sample (94.7) is 25× below threshold. Two ways to close:
1. Finish z2A.py (direct power on ‖A D²[h,h]‖): one iteration ≈ 1 h (forward + adjoint Neumann, adjoint transient ~7e4), repeatedly killed by environment restarts.
2. Extend Hessian Lanczos to v7–v10 (σ_i‖H_i‖ per direction, ~each one run) so the tail starts at σ₁₁ ≲ 17: tail 17·60.9 = 1035, budget ≈ 0.15–0.2 provided v7–v10 Hessian norms are like v2–v6 (33–63).
Route 2 is shorter and is next.
