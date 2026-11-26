# 510 — NK budget in matching norms: what Y has to beat

Doc 494 §3 asked for Y ≲ 1e-4 (and planned for 1e-5) using guessed constants: ‖A‖ ~ 10, Z₂ ~ 25. Those guesses are not tied to the norm Y is measured
in. Here the norm is fixed first and the constants are derived in it.

## 1. The choice of time norm decides everything
- **Y as built (docs 494–509)** is ℓ²_k(V′): Y² = Σ_k ‖R_k‖²_{V′}.
- **L² in time cannot close Z₂.** The triple product Σ_{j+l=k} ∫ u_j·∇v_l w̄_k needs one factor in ℓ¹_k (L^∞_t). With ℓ²_k(V) the bilinear bound fails
  outright. So 494's Z₂ ~ C_S/ν was missing a time-convolution constant.
- **Natural choice: X = ℓ¹_k(H¹) (the Wiener algebra in t).** Then ‖B(u,v)‖_{ℓ¹(H⁻¹)} ≤ C_L‖u‖_X‖v‖_X with no time constant. The residual space dual
  to the test side is ℓ^∞_k(H⁻¹): **Y_∞ = max_k ‖R_k‖_{V′} ≤ Y_{ℓ²}**, so the current 1.9e-4 is already an upper bound for it.
- **The price moves to ‖A‖.** A: ℓ¹(H⁻¹) → ℓ¹(H¹) is bounded by the ℓ¹ operator norm, which is the max over input k of Σ_k′ ‖A_{k′k}‖. For a
  time-periodic base flow L is not k-diagonal, so this column sum is a quantity the certificate has to produce. It does not follow from per-k gaps.

## 2. Spatial constant (explicit)
For u ∈ H¹₀(Ω), Ω ⊂ ℝ², vector-valued:
- Ladyzhenskaya: ‖f‖₄⁴ ≤ 2‖f‖²‖∇f‖² per component, so ‖u‖₄² ≤ 2‖u‖‖∇u‖ ≤ ‖u‖²_{H¹}.
- Hence |∫u·∇v·w| ≤ ‖u‖₄‖∇v‖‖w‖₄ ≤ ‖u‖_{H¹}‖v‖_{H¹}‖w‖_{H¹}, and **Z₂ ≤ 2** (from B(u,v) + B(v,u)) in X = ℓ¹_k(H¹), with no 1/ν.
- **Caveat.** Test functions do not vanish at the interface r = R (gal carries trace dofs). Ladyzhenskaya then needs an extension across r = R. For the
  annulus 1 < r < 60 an extension by reflection gives a constant ≤ 2, so Z₂ ≤ 4 with margin.
- **Why the full H¹ norm and not ‖∇u‖ alone.** With ‖∇u‖ alone, Poincaré on the 60-wide annulus costs c_P ≈ 2R/π ≈ 38, so Z₂ would be about 80. Measuring Y
  in (H¹)′ instead of D′ only lowers it.

## 3. Resulting requirement
Radii polynomial: Y‖A‖ ≤ ρ(1 − Z₁) − Z₂‖A‖ρ²/2… gives

  Y ≲ (1 − Z₁)² / (2 Z₂ ‖A‖²)  with Z₂ ≤ 4.

| ‖A‖ (ℓ¹(H⁻¹) → ℓ¹(H¹)) | Y needed (Z₁ = 0.5) |
|---|---|
| 10 | 3e-4 |
| 25 (≈ 1/ν, ν = 0.04) | 5e-5 |
| 50 | 1.2e-5 |

**Reading.** ‖A‖ ≥ 1/ν = 25 at least, because the Laplacian scale alone forces it. So the honest target is **Y ≲ 5e-5 at best**. With Y_ℓ² = 1.9e-4 now, the
remaining factor is ≥ 4 even in the most favourable case. Two cheap gains are available:
- **(a) Measure Y_∞ = max_k instead of the ℓ² sum.** This gains up to about √(2K + 1) ≈ 4.6 if the residual is spread over k. The m-tail is concentrated
  at k = 1–3, so expect about 1.5–2×.
- **(b) Use the (H¹)′ dual instead of D′ for the m-tail weight.** The (r/m)² factor becomes 1/(1 + m²/r²), a gain of about 1 since m ≫ r there.

## 4. What decides it
‖A‖ in ℓ¹(H⁻¹) → ℓ¹(H¹). Until the certificate side produces it, Y is not the bottleneck to chase blindly. The order-of-magnitude check above says the
current Y fails by a factor of 4 or more. Lowering Y further needs M > 128 in the gal part (the m-tail is gal × gal truncation at r = 40–60). So **the next
real lever is the ‖A‖ column-sum bound**, together with (a).
