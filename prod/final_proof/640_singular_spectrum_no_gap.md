# 640 — Singular spectrum of the k=1 far-field block: no gap; doc 639 §3 mode-split is dead

Certified inertia counts (LDL, cn=6e-11, no pivot swaps) of B_w*B_w − s²I, PH+WB, dx=2, dy=0.75, x∈[100,1000]:

| amplification 1/s | # singular values below s |
|---|---|
| 120 | 7 |
| 80 | 27 |
| 50 | 67 |
| 30 | 168 |
| 20 | 352 |
| 12 | 1134 |

Count grows ~ (1/s)^{1.5–2}: a discretized continuous spectrum (free-Oseen long waves; 1/ε₁=170 is the
continuum edge), not a few isolated modes. In the continuum the near-critical subspace is infinite-dimensional,
so the "m smooth modes + small complement" split of 639 §3 cannot work. Killed.

## Consequence: put all the amplification in A₀ (explicit), certify only (I+T)⁻¹
𝓛⁻¹ = (I+T)⁻¹A₀⁻¹ with A₀⁻¹ exact (Lemma R, ≤170 in the decay norm). The grid then only has to carry
T = A₀⁻¹C, whose size is set by the wake coefficients (~1/√x), and ‖(I+T)⁻¹‖ is O(1)
(‖T⁴‖≈0.4 from the 620s). Symbol error of A₀⁻¹∇ vs grid ≤ π h_y/ν in y; x is hyperbolic after phase-factoring,
error O(U ξ³h_x²)/|σ|² bounded. Multiplied by sup|u_W|·‖(I+T)⁻¹‖ (≈0.1·3) the Neumann condition needs
h_y ≲ 0.05–0.07: a y-refined certificate of (I+T) alone, which is far cheaper than certifying 𝓛 (no 158 dynamic range).
Next: certify σ_min(I+T_h) on a y-refined grid and bound ‖T−T_h‖ via the explicit symbol estimate.
