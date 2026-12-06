# 792 — NK budget with the phase-split norm: provisional, and now binding in the quadratic condition

Latest assembled budget (per 7xx docs): Y₀ ≈ 4e-5, b ≈ 10.5 (≈ 15 conservatively), Z₂ ≈ 47, Z₁ ≈ 0.47 (model term
10.5 × 0.043 plus tail and cut), giving (1 − Z₁)² ≈ 0.28 against 2Y₀bZ₂ ≈ 0.04: margin ≈ 7×.

Phase-mode accounting (784–791):
- Y: unchanged (790);
- b: 1/γ removed by the split norm (785);
- Z₂: ×13 on the sampled sup (791b), in raw packed-coefficient units.

If the ×13 carried over unchanged into the NK norm: 2Y₀b(13 Z₂) ≈ 2·4e-5·10.5·611 ≈ **0.51 > 0.28**. The NK condition
would fail by ≈ 2× (≈ 3× at b = 15).

The ×13 is not yet in the NK norm. The two factors that decide it are γ (5.4e-5 raw vs 2.6e-4 in the weighted
norm of 750, i.e. ÷4.9) and the bulk ‖D²‖, both norm-dependent. The rerun of z2phase2 now saves the D² vectors
so both can be re-measured in the NK norm. If the ratio falls by the γ factor alone, ×13 → ×2.7, and the budget
reads 2Y₀b(2.7 Z₂) ≈ 0.11 < 0.28: it closes, with a ≈ 2.5× margin.

Levers if it does not close:
- (a) Choose κ minimally per component. The split norm only needs the phase term in Y, where it is harmless, so
  use κ_Y = 1 on the residual side and estimate Z₂ in a norm without the phase term, paying 1/γ only on the
  second-order *correction*, which is O(Y²);
- (b) Use the Poincaré phase condition ℓ = ẏ(0) instead of w_E, with Ω bordering; the 0.792 pair's phase
  content is then measured against a different functional;
- (c) Reduce Y₀ by one more orbit refinement.
