# 642 — Production split for k=2–4, and what the factor-2 loss does to the budget

## k=2–4 (ipp.py, PH+WB, dx=2, dy=0.5)
| k | ‖T_p‖ | Neumann ‖(I+T_p)⁻¹‖ ≤ | free 1/ε_k | ×1.064 transit allowance | continuum ‖𝓛_k⁻¹‖ ≲ |
|---|---|---|---|---|---|
| 1 | 0.90 | (measured 1.69; Neumann fails) | 170 | 181 | 310 |
| 2 | 0.204 | 1.26 | 43 | 46 | 58 |
| 3 | 0.076 | 1.08 | 19 | 20 | 22 |
| 4 | 0.036 | 1.04 | 11 | 11.7 | 12.2 |
(power iteration also returns ‖(I+T_p)⁻¹‖ = 1.000 for k≥2: T_p annihilates high-frequency directions.)
For k≥2 the Neumann series closes outright: no inverse certificate is needed for (I+T_p), only ‖T_p‖ < 1
with the O(h²) transfer (‖T_p‖ ≤ 0.21 leaves ~4× room). For k=1, (I+T_p)⁻¹ still needs the inertia certificate
(cheap: no 158 dynamic range, condition ~2).

## Budget impact (621/624/626 conventions: far-field contribution to b ≈ ‖𝓛₁⁻¹‖/T_period, T=16.4)
- discrete 158 → 9.7 per period; continuum-rigorous 310 → 18.9.
- 621: b ≈ max(disc ≈ 9–11, exterior) up to coupling; budget closes for b ≲ 25.
- With 18.9 the far field becomes the binding block: b ≈ 20–25. **Inside the budget, but the 3–6× margin of 626
  shrinks to ~1–1.3×.** Honest: this is now marginal and depends on the interface coupling constant.

## Ways to recover the factor 2 (ranked)
1. Difference form: ‖𝓛⁻¹‖ ≤ ‖𝓛_h⁻¹‖ + ‖[(I+T_p)⁻¹−(I+T_{p,h})⁻¹]A_tr⁻¹‖ + ‖(I+T_{p,h})⁻¹(A_tr⁻¹−A_{tr,h}⁻¹)‖.
   First correction ≈ 0.02·1.7²·181 ≈ 10. The second needs A_tr⁻¹ − A_{tr,h}⁻¹ — the same non-smoothing
   transfer problem, but now for a pure transport–diffusion operator, where the transit-time / Feynman–Kac
   machinery applies to both the continuum and the discrete chain (a discrete random walk with the same drift).
   A coupling of the two walks would bound the difference by O(h) × transit time. Promising.
2. Use the period-map budget with the far field entering only through the k=1 slow pair (most of the 158 is in
   directions that the disc block does not excite) — needs the interface item anyway.
