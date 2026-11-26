# 514 — Correction to 510–513: NK needs Y₀ = ‖A F(x̄)‖, not b·‖F(x̄)‖. With this, the margin looks like about 10×

## The error in 510–513
Radii polynomial for T(x) = x − A F(x), with A ≈ DF(x̄)⁻¹:

  Y₀ ≥ ‖A F(x̄)‖,  Z₁ ≥ ‖I − A DF(x̄)‖,  Z₂ ≥ ‖A‖·Lip(DF) = b·L.

There is a zero in the ball of radius ρ if Y₀ + Z₁ρ + Z₂ρ²/2 < ρ, which holds for some ρ iff **2 Y₀ b L < (1 − Z₁)²**.

510–513 bounded Y₀ ≤ b·Y with Y = ‖F‖_{V′}, which gives 2b²LY. **That is where the b² came from**, and with b ~ 300 it is a factor of 300 lost. The residual
is not a worst-case forcing: A F(x̄) is the actual Newton correction, so its size is the distance from x̄ to the true orbit. It has no reason to be b
times ‖F‖.

## What Y₀ is, physically, and current evidence for its size
Y₀ ≈ the distance from x̄ to the true orbit in L^∞_t(H¹). Three independent indications:

| evidence | size |
|---|---|
| W (wake-resolved, independent discretisation) vs gal on the overlap 40–60 (504, 508): \|ψ_gal − ψ_ext\| | 1–3e-6 in ψ, ~1e-5 in u |
| 511 δ-solve: the hi-M correction that would absorb the m-tail | \|δψ\| ≤ 1.3e-6, so δu ~ (m/r)δψ ≈ 5e-6 |
| Ω spread across lift / no lift / coupling variants (508, 509h) | ≤ 2e-6 (relative 5e-6) |

So **Y₀ ~ 1e-5** (H¹ velocity), as an estimate, not yet a bound.

## NK condition with Y₀ ~ 1e-5, L ≤ 4, Z₁ = 0.5

| b | 2Y₀bL | condition < 0.25 |
|---|---|---|
| 50 | 0.004 | passes, 60× margin |
| 300 | 0.024 | passes, 10× margin |
| 1600 | 0.13 | passes, 2× margin |

**This reverses the 510–513 conclusion.** R60_4 is plausibly already accurate enough, and the binding item is a *rigorous* Y₀.

## How to bound Y₀ rigorously (the real next item)
- Y₀ = ‖A F(x̄)‖ is one more application of the certificate's inverse, to the residual as right-hand side. In the monodromy route this is a
  validated forced integration over one period with forcing F(x̄), plus the Floquet solve (456 §1). That is the same machinery as one column of M.
- Split F = F_band + F_tail.
  - A F_band is in gal's space, and gal's Newton correction at convergence is ≤ |R| ≈ 2e-6 in the discrete norm.
  - A F_tail is where the 1.8e-4 V′ m-tail lives. Its size is set by how the linearised flow responds to forcing at 128 < |m| ≤ 256 in r = 40–60. High-m data is
    dissipated (ν m²/r² ≈ 0.6 at m = 200, r = 50) and advected out within about 10 time units, so the response is ~ forcing / (ν m²/r²) ~ 3e-4 in vorticity
    dual units, which is ~ 1e-5 in velocity. That is consistent with the δ amplitude.
  - **Lemma to prove:** a high-m resolvent bound. For data supported at |m| > M in r ∈ [r₁, R], the linearised response satisfies
    ‖u‖_{H¹} ≤ C (r/M)²/ν · ‖f‖ (+ transport). This is a parabolic estimate, because the m²/r² term dominates advection's m-coupling by about a factor of 6
    at these m. It would give Y₀(tail) rigorously, and the δ-solve's in-band spill (511 §6) enters only as a *second-order* term in Y₀,
    not as a residual.
- **Retraction note.** 511 §6(b) killed δ as a residual-reduction device. That kill stands. But δ's amplitude is exactly the Y₀(tail) estimate, which is what
  NK needs.
