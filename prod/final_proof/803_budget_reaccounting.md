# 803 — Re-accounting the split budget: correction to 802, and Z₁ needs the same split

## Correction to 802
802 said the "refined orbit f" has Y = 1.5e-5 and that switching to it closes the budget. Wrong: 1.5e-5 is the
*disc* piece of the same orbit (712). Y₀ = 1.52e-5 (disc) + 2.56e-5 (gluing, 718 Anderson round 4) = 4.1e-5, and
the gluing piece is at the closure loop's noise floor (W solver/street tolerances; 718 round 5 predicts only
5.8e-6 → 4.9e-6 weighted). There is no free factor of 2.7 in Y₀.

## Additive accounting (replaces 2·Y₀·b·Z₂)
A = A_c + A_d (complement part on range(Q), deflated/bordered part). With Z₂⁰ = 47 the unamplified ‖D²F‖
(792; the old 118 = 47 × 2.43 folded the phase amplification in multiplicatively):
- Y_A ≤ (σ_{k+1} + α_r)·Y₀ + (deflated-block term; 790: harmless, ≲ 1·Y₀) ≈ (3 + 0.03 + 1)·Y₀ ≈ 4·Y₀,
- Z₂_A ≤ (σ_{k+1} + α₂ + p)·Z₂⁰, with p = 2.43 the deflated/phase term of 792b,
- Z₁ = ‖I − A·DF‖ ≤ (σ_{k+1} + α_{Z₁})·ε_model + (deflated part), ε_model ≈ 0.043 (the "model term" of 792 was 0.043·b).
Closure: 2·Y_A·Z₂_A < (1 − Z₁)².

## Numbers
With k ≈ 10 (σ₁₁ ≈ 3), α_r = 0.03, α₂ ≈ 12–15 (extrapolated from 802), p = 2.4:
  2 · (4 · 4.1e-5) · ((3 + 15 + 2.4) · 47) ≈ 0.31,   (≈ 0.26 at α₂ = 12)
against (1 − Z₁)² — at Z₁ = 0.47, 0.28. **At the threshold, within the uncertainty of α₂.**

## The new open item: Z₁
With A's top singular values in the hundreds, the old Z₁ = 0.47 (computed as 10.5 × 0.043 + tail + cut) is void:
naively Z₁ ≈ 666 × 0.043 ≈ 29. Z₁ must be split exactly like Y and Z₂: α_{Z₁} = sup over unit h of
(Σ σᵢ² (vᵢ·(DF_true − DF_disc)h)²)^{1/2}/ε_model. The model error is truncation-scale (small scales, m- and k-tails,
the strip/disc interface), the same scale class as the residual, which had alignment 5e-5 — so α_{Z₁} small is
expected, but it is unmeasured and it now gates everything (Z₁ must stay ≲ 0.47 for the threshold above).

## Order of work
1. α_{Z₁}: the model-error operator's range against v₁…v₄ (cheap if the model error is available as an operator
   applied to a few dozen directions; same adjoint machinery).
2. α₂ certified (Hessian Lanczos per vᵢ) and σ₅…σ₁₀ with their vᵢ (GKL resumable from /tmp/gkl.npz).
3. If (1)–(2) land as expected the budget sits at ≈ 1.0–1.1×; the remaining lever is Z₂⁰ itself (47, sampled sup)
   or the gluing noise floor (W tolerances).
