# 623 — Beyond the band exit (x ≳ 95/k²) the wake shear is stabilizing for the forced harmonics. The true k=1 far-wake resolvent is at most about 1.14× free Oseen in the W norm. 622's Neumann bound was pessimistic by a large factor, so the far field can start at R₀ ≈ 100.

## Experiment (wakek1.py)
- **Equation:** the harmonic-k linearized vorticity–streamfunction resolvent about the similarity mean wake (605 calibration: virtual origin −20, b = 2√(νx), u_d·b·√π = 1.4, V from continuity, Ω_W = V_x − U_y, the full (u·∇)Ω_W production term), compared with free Oseen.
- **Domain:** strip x ∈ [100, 600], |y| ≤ 40, dx = dy = 0.5, central differences, outflow sponge. N = 1.6e5 per field; sparse direct solve in about 8 s.
- **Forcing:** a localized Gaussian blob. Measured quantity: the envelope of W|ω|.

| forcing (x, y, width), k | sup W\|ω\| ratio wake/free | downstream ratio at x = 300 / 500 |
|---|---|---|
| (150, 0, 3), k=1 | 1.09 | 0.63 / 0.32 |
| (105, 0, 3), k=1 | **1.14** | 0.53 / 0.25 |
| (120, 4, 3), k=1 | 1.02 | 0.42 / 0.16 |
| (150, 0, 8), k=1 | 1.02 | 0.37 / 0.15 |
| (200, 8, 4), k=1 | 0.98 | 0.48 / 0.27 |
| (110, 0, 3), k=2 | 0.96 | 0.02 / ~0 |

## Reading
- **The wake damps** the forced k ≥ 1 response relative to free Oseen once downstream of the forcing. The only excess is local, ≤ 14%, near the forcing point.
- **This matches the WKB picture (556).** At fixed frequency kΩ, the local dimensionless wavenumber s = (kΩ/U)·b(x) exceeds the OS band edge s_max ≈ 1.28 once x > 95/k². Beyond that the shear only enhances decay.
- **Why Neumann was pessimistic (622: 6.6 at R₀ = 200).** It bounded |(u·∇)Ω_W| by its size and dropped its phase and stabilizing sign. The real operator is not "Oseen + small"; it is "Oseen + a stabilizing shear".
- So the real far-field constant at k=1 is ≈ C_1^W × 1.14 ≈ 240 in resolvent units, about 14 per period, starting at R₀ ≈ 100.

## How to make this rigorous (the remaining analytic task, now well-posed)
The statement to prove: for x ≥ R₀ ≈ 100 and k ≥ 1, the harmonic-k wake operator 𝓛_k = ikΩ + Ub·∇ − νΔ + (·∇)Ω_W satisfies ‖𝓛_k⁻¹‖_W ≤ κ·C_k^W with κ ≈ 1.2.

Possible routes:
1. **Validated finite strip plus Neumann tail.** Compute 𝓛_k⁻¹ on [R₀, X] with interval/a-posteriori bounds (this experiment, made rigorous: a sparse validated solve with a residual bound). Beyond X ≈ 2000–3000, use the 622 Neumann tail, where the coupling is < 1. Purely computational.
2. **Local OS-stability energy estimate.** Find a quadratic form, a weighted energy with a y-dependent multiplier from the stable local OS adjoint, whose derivative along the wake is negative beyond the band. This is research-level, but the numerics now say it is true with room to spare.

**Recommendation: route 1.** The sizes are known: N ~ 1.6e5 per 500 units of x, so x ∈ [100, 3000] at dx = 0.5 is N ≈ 9e5. Coarser dx is fine for x > 500, where b > 9.

## Item-6 summary
Free Oseen is proved (Lemma R). The W-norm resolvent constants are computed. The k ≥ 1 far field is numerically non-amplifying beyond x ≈ 100, with a concrete validated-numerics route. k = 0 is A2. **The hardest part of the unbounded domain now reduces to validated numerics plus one Neumann tail.**
