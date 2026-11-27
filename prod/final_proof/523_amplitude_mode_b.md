# 523 — b is set by the Hopf amplitude mode, not by a transient: b ≳ 1/(2σ) ≈ 73, and the "T_eff ≈ 5" hope of 522 is wrong

## 1. Krylov data redone in the right norm
522 used Euclidean norms of element coefficients. The Gram matrix of the Krylov basis (|u|_L² energy, `gnorm.py`) has condition number 500, so those
singular values were distorted (σ_max(H̄) = 17.4 was a norm artefact). In a G-orthonormal basis (Ĥ = R H R⁻¹, R = chol of the Gram matrix):

| RO = 60, sponge on [48, 60], k = 13 | value |
|---|---|
| ‖M‖ on Krylov complement of the near-neutral pair | 1.55 |
| ‖(I − M_c)⁻¹‖ | 4.5 |
| ‖M_c^n‖, n = 0…5 | 1, 1.55, **1.83**, 1.66, 1.06, 0.28 |
| Σ_n ‖M_c^n‖ | 8.0 |

The transient grows for two periods before decaying, so the sum is 8, not the ≈ 1/(1 − 0.66) ≈ 3 of a normal operator. Trapezoid in time: ∫‖Φ‖dτ ≈ 7.5·T ≈ 120.

## 2. Direct decay run (integ6c, 3 periods, 10 min) from the worst Krylov direction (top singular vector of M_c²)
|u|_L² = 0.97 → 1.58 (t = T) → 2.46 (2T) → **3.56 (3T)**, growing **linearly**, with no sign of decay. The final field is in r ∈ [5, 30]
(70%), broadband in m. The Krylov complement is not clean: the direction leaks into the near-neutral pair, and that pair is not a simple multiplier.

## 3. The near-neutral pair is phase + amplitude (Hopf) modes
Every truncation so far shows **two** multipliers near 1, never one:

| model | near-1 multipliers |
|---|---|
| floq.py FD (447) | 1.013 ± 0.178i |
| integ6c, RO = 48, sponge on [36, 48] | 1.089, 0.865 (both real) |
| integ6c, RO = 60, sponge on [48, 60] | 0.988 ± 0.137i |

A single displaced phase multiplier stays real, so a complex pair means two eigenvalues collided. At RO = 48, before the collision, the two
eigenvectors have the same radial profile (`rad.py`; energy in r ∈ [5, 15] / [15, 30] / [30, 40]: 0.20/0.44/0.35 vs 0.26/0.44/0.28) and the same m-content.
That is what the Stuart–Landau picture predicts: the amplitude mode and the phase mode ẋ̄ share the shape of the oscillating part of x̄.
Docs 447, 489 and 522 read this pair as "phase mode displaced by model error". That reading is withdrawn.

**Physical prediction.** Re = 50 is 7% above the Hopf point. The amplitude perturbation on the limit cycle decays at rate 2σ, where σ is the linear
growth rate of the base-flow global mode. From the Stuart–Landau coefficients at Re = 50 in arXiv:2410.03330 (Table 1, D/U units):
σ = ε·Re(a₀) ≈ 0.0137 (WNA), 0.0130 (DNS fit). In our units (radius, so time unit = (D/U)/2): λ_a = 2σ/2 ≈ 0.0137, and

  **μ_a = e^{−λ_a T} = e^{−0.0137·16.4} ≈ 0.80**, with integrated decay 1/λ_a ≈ **73**.

RO = 48 gives 0.865, which is consistent. At RO = 60 the model error in the phase multiplier (≈ 0.09 at RO = 48) is larger than the gap
1 − μ_a ≈ 0.2 / 2, so the pair collided. The linear growth in §2 is that collided pair, an artefact. The physics underneath is a weakly damped real mode.

Nonlinear frequency shift: Im(a₁)/Re(a₁) ≈ −3.4 (WNA) / −2.5 (fit). The amplitude eigenvector is tilted along the phase direction, so the spectral
projector norm is ≈ √(1 + c₃²) ≈ 2.7–3.5.

## 4. Consequence for b and NK
b = ‖DF⁻¹‖ on the bordered complement contains this mode exactly. No preconditioner removes it, because it is a property of the true inverse:

  **b ≥ 1/λ_a ≈ 73** (unit projector), realistically **b ≈ 73 × 2.7–3.5 ≈ 200–250**.

The 522 "effective T ≈ 5 ⇒ b ≈ 40–100" is wrong. The measured forced responses saturated fast only because the tail forcing barely projects on the
amplitude mode (it is high-m Gibbs ringing). That is a statement about Y₀, not about ‖A‖.

| Y₀ (520 proxy) | b = 73 | b = 200 | b = 250 |
|---|---|---|---|
| 2.6e-4 (R = 48) | 0.15 | 0.42 | 0.52 |
| 6.5e-5 (R = 36) | 0.04 | 0.10 | 0.13 |

(2Y₀bL with L = 4; need < (1 − Z₁)² ≤ 0.25.) **At R = 48 NK does not close with the b·L form of Z₂.** At R = 36 it closes with 2× margin, but R = 36
carries the Ω bias of −8e-6 (521).

Two norm caveats:
- §§1–2 measure L²→L² velocity. NK (510) is posed in L^∞_t(H⁻¹) → L^∞_t(H¹). The amplitude-mode bound 1/λ_a carries over: the mode is smooth
  and wake-scale, so its H¹/L² ratio is O(1).
- The L² transient numbers (Σ‖M_c^n‖ = 8) are polluted by the collided pair. They should not be used.

## 5. Where the margin can come from
1. **Z₂ by structure, not b·L.** The amplitude component of A B(v, w) is (1/λ_a)⟨a*, B(v, w)⟩/⟨a*, a⟩, where a* is the adjoint amplitude mode.
   Adjoint global modes of the cylinder wake are localized near the body and upstream (wavemaker). If ‖∇a*‖_∞ is O(1), then
   |⟨a*, v·∇w⟩| ≤ ‖∇a*‖_∞‖v‖‖w‖, an L²·L² bound in place of H¹·H¹·L. The 73× factor then multiplies a smaller constant, and the rest of A
   has b ≈ 1.55/(1 − 0.63)·T-scale without the slow mode. This splits Z₂ = Z₂^(a) + Z₂^(⊥) and is the natural next computation: a* from the adjoint
   stepper (transpose of integ6c's linearization, run backward), then the ⟨a*, B⟩ constant.
2. **Smaller Y₀.** R = 36's 6.5e-5 already passes, if its Ω bias can be removed (better W inflow/nudging near the body).

Scripts: `gnorm.py` (Gram matrix of the Krylov basis from the integ6c export), `rad.py` (radial/m energy split of Ritz vectors). Run: `/tmp/dec60.bin`, 3T.
