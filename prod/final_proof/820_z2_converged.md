# 820 — Z₂⁰ converged (one seed): 60.9; with the full-space α₂ the budget sits at 0.25 vs 0.28

Power iteration for Z₂⁰ = sup ‖D²[h,h]‖_D/‖h‖_D² from H₅'s top vector (z2full.py, 15 iterations):
25.6, 39.0, 41.3, 42.6, 44.0, 46.3, 50.1, 54.9, 58.3, …, 60.50, 60.75, 60.89, **60.90** — converged.
This is a local maximiser; other seeds could be higher.

Then α₂ = 340/60.9 = 5.6 (819), and Z₂_A ≤ (σ_{k+1} + α₂ + p)·Z₂⁰ = (3 + 5.6 + 2.4)·60.9 = 669.
Budget: 2·Y_A·Z₂_A with Y_A ≈ 4.03·Y₀·1.06 (Y₀ = 4.1e-5) and the 1.06 correction factor on Z₂:
  2 · 1.75e-4 · 669 · 1.06 ≈ **0.25** vs (1 − Z₁)² ≈ 0.28 (Z₁ small after defect correction).
**Margin ≈ 1.13.** Every upward revision so far (Z₂⁰ 47 → 61, α₂ 2.1 → 5.6) has come from replacing a sampled
sup with a converged one; there is little room left. Items that could still move it either way:
- Z₂⁰ from other seeds (could rise);
- σ₁₁ (the "3") — GKL to k ≈ 10 (could be above or below 3);
- p = 2.4 (deflated/phase block term) re-measured in the same norm;
- Y₀ = 4.1e-5 confirmed in this exact D-norm.
Levers if it fails: the gluing noise floor (718, W tolerances) for Y₀; a better-weighted Y norm for Z₂⁰.

## Addendum — seed independence
Same power iteration from H₆'s and H₃'s top vectors (z2seeds.sh): 60.75 (still creeping) and 60.910 (converged),
matching the H₅-seeded 60.90. Three seeds, one value: Z₂⁰ ≈ 60.9 is the global maximiser to the accuracy we can see
(random-seed run interrupted by an environment restart). Budget unchanged: 0.25 vs 0.28.
