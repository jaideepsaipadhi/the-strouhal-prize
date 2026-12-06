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

## 792b — In the NK norm the factor is ×2.4, and the budget closes at b ≈ 10.5 (≈ 2.9× margin), not at b = 15
`scripts/a412/z2nk.py`: the saved D²[x, x] (Y-only) and phase scalars, re-measured in 750's NK norm
(enstrophy + 0.1·energy on Y via the per-m Gram; z0 × 0.25, F × 0.05, GK × 2.6e-4). The split-norm phase term is
|w·D²/w·v|·‖v‖_D (norm-invariant form of κ|w·r|/(γ‖w‖*), κ = 1); ‖v_E‖_D = 0.413.

| direction | bulk ‖D²‖_D | phase term | ratio |
|---|---|---|---|
| 0.584 ± 0.569i | **12.7** | 9.63 | 0.76 |
| 0.792 ± 0.099i | 7.84 | **30.7** | 3.9 |
| band 0.721 | 5.03 | 5.93 | 1.2 |
| band 0.777 | 0.68 | 2.97 | 4.4 |
| band 0.585 | 0.90 | 2.70 | 3.0 |
| others | ≤ 2.1 | ≤ 4.9 | 0.2–2.3 |

**Sup ratio (max phase / max bulk) = 2.43.** The ×13 of 791b was a raw-coordinate artefact (γ = 5.4e-5 raw vs
‖v‖_D-based scaling in the NK norm).

Budget with Z₂_R = 2.5·Z₂ ≈ 118:
- b = 10.5: 2Y₀bZ₂_R ≈ 2·4e-5·10.5·118 ≈ 0.099 < (1 − Z₁)² ≈ 0.28. **Closes, margin ≈ 2.8×.**
- b = 15: 0.14 against (1 − Z₁)² ≈ 0.11 (Z₁ ≈ 0.67 there). **Does not close.**

So the phase mode costs a factor ≈ 2.5 in the quadratic condition, which turns the earlier 7× margin into ≈ 2.8×
at b = 10.5 and makes b itself the deciding number. The sample sup (12 directions) is not a certified sup. The
Lanczos sup on the constrained second-order form remains the honest closing step, and b must be pinned at the
≈ 10 level, not 15.
