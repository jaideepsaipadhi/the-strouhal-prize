# 647 — Interface (disc block ↔ far field at x≈100): what the coupling is and what has to be computed

Block form per harmonic: [[L_D, C_DF],[C_FD, L_F]], with L_F⁻¹ ≲ 215 (646, continuum, W-L²) and the disc block's
b_D ≈ 9–11 per period. Schur: ‖𝓛⁻¹‖ is controlled by L_F⁻¹, L_D⁻¹ and the loop gain g = ‖L_D⁻¹C_DF L_F⁻¹C_FD‖.

## Two channels of F→D (upstream) influence
1. **Vorticity transport/diffusion upstream.** E_k decays upstream like e^{−2λ|x|}, 2λ = 25: across an overlap of
   Δ = 1 the factor is e^{−25}. Negligible. The disc→far channel C_FD is O(1) (the wake simply flows out).
2. **Biot–Savart.** Far-field vorticity induces velocity inside the disc block. That velocity is advected against
   the disc-block base gradients (production u_F·∇Ω_D). This is elliptic and only algebraically small. It is the
   real coupling.

## Obstruction found while scoping
The natural estimate ‖u_F‖_{L∞(disc)} ≤ (2πΔ)⁻¹‖ω_F‖_{L¹} fails in the certificate norm: ‖ω‖_{L¹(x≥100)} is NOT
controlled by ‖Wω‖_{L²}. Along the wake 1/W² ≈ 1/(x(1+y²/2x)), so ∫1/W² ~ ∫√(2π)/√x dx diverges logarithmically
... actually like √X. So channel 2 needs either
 (a) a split: near part (100 ≤ x ≤ X_n) via ‖1/W‖_{L²} (finite, ≈ (2π)^{1/2}(2√X_n)^{1/2}), far part via the
     dipolar decay of the induced velocity: the k≥1 harmonics carry zero net circulation along the wake per
     period, so the induced field from x ≫ 100 decays like |x|⁻² (dipole), which is summable against the W-L²
     density; or
 (b) do the coupling in the velocity/stream-function variable already present in the block certificate
     (ψ = Δ⁻¹ω is part of B = [[A₀, C_y],[I, Δ]]): the cut then is in ψ, whose trace at x≈100 is bounded by the
     block certificate directly.
(b) looks cleaner: the far-field certificate already controls ‖Wψ‖ through the second block row.

## What to compute next
- Trace bound: ‖ψ_F|_{x∈[100,100+Δ]}‖ in the disc block's norm per unit far-field forcing, from the certified
  B_w (one extra solve + inertia, same machinery).
- The disc block's sensitivity to a boundary ψ datum on its outflow cut (from the period-map solver, its
  existing outflow closure g, 419/520).
- Loop gain g = product of the two with L_F⁻¹; closes if g ≲ 0.3.
