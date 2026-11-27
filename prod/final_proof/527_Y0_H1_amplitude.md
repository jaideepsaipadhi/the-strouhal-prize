# 527 — The two open factors in Y₀ at R = 48, M = 176: H¹ costs 4.4×, amplitude accumulation is negligible

## H¹ norm of the response (`h1.py`, final state of the M = 176 tail-forced run)
|u|_L² = 7.19e-6 and |ω|_L² = 3.15e-5, so the ratio is 4.38. This matches the (m/r) ~ 4 estimate.
Scaled to sup over the period (×1.13), **Y₀ in H¹ ≈ 3.6e-5**.

## Amplitude-mode projection (`proj.py`)
- **Setup.** The RO = 48 Arnoldi export uses the same radial basis and permutation; its MM = 96. Project the response's m ≤ 96 part onto the
  G-orthonormal Krylov basis and apply the left Ritz vector of μ_a = 0.865.
- **Results:**
  - |response| on m ≤ 96: 6.0e-7, which is 8% of the total. The response is high-m, as expected for tail forcing.
  - Its component in the Krylov span, which contains the near-neutral pair, is 7.7e-10.
  - The amplitude coefficient, with r_a normalized to unit norm, is **5.3e-10**.
- **Accumulation.** Over all periods this adds ≤ |α|·κ/(1 − μ_a) ≈ 5e-10·6.5/0.135 ≈ 2.5e-8. That is 3e-3 of Y₀. **Negligible.**
  The worst-case ×17 of 526 does not occur. The tail forcing is lateral/upstream and high-m, so it does not see the wake-scale slow mode.
- **Caveat.** The left Ritz vector comes from a k = 13 Krylov space. It is approximate, but a ×1000 orthogonality is far beyond that error.

## NK budget (R = 48, M = 176)
2Y₀bL = 2·3.6e-5·300·4 = **0.086**. Closure needs (1 − Z₁)² > 0.086, i.e. **Z₁ < 0.71**.
- Y₀ is now measured in the NK norm, H¹ velocity. It is still a proxy: tail-only forcing, one model of the exterior (m0free).
- b ≈ 300 (523/524), L = 4 (510).

## Remaining items for an NK verdict
1. **Z₁ = ‖I − A DF(x̄)‖** for the A actually used. A is gal's discrete inverse composed with the W/exterior closure, so Z₁ is driven by
   - (i) the Galerkin truncation tail, m > 176, k > 10, radial, acting through DF;
   - (ii) the closure mismatch at the interface (F_A ~ 4e-5 at R = 48).
   Each needs a bound, not a proxy.
2. **Rigorous b.** So far it is Krylov plus Stuart–Landau. It needs an a-posteriori bound on the truncated inverse plus a tail estimate.
