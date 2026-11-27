# 533 — Dissipation integral Γ measured: 0.32–0.69 per unit L² direction. With 532 route C, Z₂ ≈ 20–50 < 180.

integ6c now prints Γ(v) = ν∫₀ᵀ‖ω(s)‖²ds, accumulated from the A-form at each step. In the 522 model the velocity sponge is folded into A, so this
includes the sponge dissipation on [48, 60]. That over-counts ∫‖∇y‖², which is conservative for the bound. The model is RO = 60 with the sponge on [48, 60].

| direction (unit L²) | Γ | ‖y(T)‖ | sup_t‖y‖ |
|---|---|---|---|
| V₀ (smooth random) | **0.692** | 1.065 | 1.065 |
| V₅ (Krylov) | 0.502 | 0.608 | 0.997 |
| neutral Ritz vector | 0.421 | 0.975 | 1.000 |
| 0.656-pair Ritz vector | 0.323 | 0.558 | 0.999 |

The energy identity (Γ = ½(1 − ‖y(T)‖²) + stretching) says that for V₀ the period-integrated stretching is ≈ 0.69 − ½(1 − 1.13) ≈ 0.76.
That is O(1), not the crude σ′TΦ*² ≈ 57. **The strain does not stay aligned with the perturbation, as expected.**

## Z₂ (532 route C: Z₂ ≤ 2c_L·Φ*·√(ΓΓ*)/ν, c_L = 0.585, ν = 0.04)
- From the samples: Φ* = 1.07, Γ = Γ* = 0.69 → **Z₂ ≈ 22**.
- Allowing for the unsampled worst direction, Φ* = 1.6 (‖M‖ on the complement was ≤ 1.55, 523) and Γ = Γ* = 1 → **Z₂ ≈ 47**.
- Small-scale directions cannot do much worse. They dissipate their energy within the period, so Γ → ½ plus a small stretching term.
- Γ* (adjoint) is assumed equal to Γ. The adjoint flow has the same energy identity with the same strain field, so this is plausible, but it has not been measured.

## Shooting-form NK budget (L², proxies)
| | value |
|---|---|
| Y₀,s | 4e-5 |
| b_s | ≤ 17 |
| Z₂,s | 22–47 (bound form, not a sample) |
| 2Y₀bZ₂ | **0.03–0.06** |
| condition | < (1 − Z₁)²; holds for any Z₁ < 0.75 |

## Status of each constant
- Y₀: measured proxy (526/527).
- b: Krylov plus Stuart–Landau (523/524).
- Z₂: analytic bound (532) with measured Γ and Φ* samples. A real sup needs Lanczos with the adjoint, or a coercive-tail argument plus a
  finite-dimensional eigenvalue bound.
- Z₁: the only constant not yet estimated in the shooting form. It is the approximation error of (I − M_N)⁻¹ against the true period map:
  - the spatial tail, coercive past κ_c, with decay e^{−(ν′κ² − σ′)T};
  - the integrator error.
