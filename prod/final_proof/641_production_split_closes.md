# 641 — Far-field FD→continuum: the production split closes it (with a factor-2 loss)

## Free split fails (ipt.py)
𝓛 = A_free(I+T_f), C = wake-transport defect + production. ‖(I+T_f)⁻¹‖ ≈ 4.99, but ‖T_f‖ ≈ 5.25 and drifts 4%
between dx=4 and dx=2. Reason: A_free⁻¹·(u_W−U)∂ₓ has symbol ≈ (u_W−U)/U·Uξ/(Uξ+iνξ²) — order ZERO for ξ ≪ U/ν = 25,
i.e. at every grid-resolved scale. No smoothing ⇒ consistency of T_f is as bad as for 𝓛 itself. Dead.

## Production split works (ipp.py)
𝓛 = A_tr(I+T_p), A_tr = ikΩ + u_W·∇ − νΔ (transport kept), T_p = A_tr⁻¹ (∇^⊥Ω_W·∇)(−Δ)⁻¹ (production via Biot–Savart).

| dx | dy | ‖(I+T_p)⁻¹‖ | ‖T_p‖ |
|---|---|---|---|
| 4.0 | 0.75 | 1.694 | 0.908 |
| 2.0 | 0.75 | 1.676 | 0.890 |
| 2.0 | 0.5  | 1.691 | 0.904 |

Grid-stable to 1%. T_p is genuinely smoothing (Biot–Savart −1, A_tr⁻¹ further gain in y), so the consistency error
‖T_p − T_{p,h}‖ is O(h²) on its range with norms of the *coefficient* ∇Ω_W only — no regularity of unknowns.
Neumann transfer needs ‖T_p − T_{p,h}‖ < 1/1.69 ≈ 0.59; observed variation ≈ 0.02. Margin ~30×.

## Resulting continuum bound
‖𝓛₁⁻¹‖ ≤ ‖(I+T_p)⁻¹‖·‖A_tr⁻¹‖ ≤ 1.7 × 181 ≈ 310,
with ‖A_tr⁻¹‖ ≤ 181 from the continuum transit-time domination (docs 634–637: free Oseen 170 × 1.04 × 1.023).
Loss vs the discrete 158: factor ≈2 (the triangle split ignores cancellation between transport and production).
k=2–4: same structure, free values 43/19/11 give ≲ 85/40/22 (to be run).

## What is left for item 6
1. Explicit constant in ‖T_p − T_{p,h}‖ ≤ C h² (coefficients from W48_1 base; stencil truncation terms). Large margin.
2. Explicit constants in the transit-time lemma (frozen variance, window tail, HLS) — already sketched in 636–637.
3. Check that b with far-field ≈310 (instead of 158) still fits the NK budget: the far field enters b via the
   Schur coupling at x≈100, so this needs the interface item; budget had ~7× slack at b≈10.5 (608).
