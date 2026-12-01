# 687 — Build step 2: time-periodic near-wake strip operator; the strip alone has no instability

strip_op.py: on [12, 48] × [−6, 6] (dx = 1, dy = 0.5, N = 925), the linearized vorticity equation about the orbit's
time-periodic base (all 21 harmonics from 686):
ω_t = −Σ_q e^{iqΩt}(u_q·∇ω + u′·∇Ω_q) + νΔω, u′ = ∇^⊥ψ, ψ = Δ⁻¹ω with ψ = 0 on the box. The crude box Biot–Savart
is to be replaced by the disc coupling. Central differences, one-sided at the box ends.
strip_mono.py: dense monodromy (RK4, 160 steps, 4 min) with ω = 0 on inflow x = 12 and on |y| = 6.
Floquet multipliers of the strip ALONE: 0.446, then |μ| ≤ 0.19 (pairs 0.187 ± 0.021i, 0.134 ± 0.117i, …).

Reading: the near wake 12 < x < 48 by itself is convective. Everything leaves or decays within a period; the largest
multiplier, 0.45, is a slow box/diffusive mode. Its amplification is transient, as 674 argued. So the near-body
instability lives in the disc and its coupling to the wake (the 679 closure sensitivity), not in the strip as such.
That supports a joint certificate of modest size.
Next (step 3): couple. Strip inflow ω at x = 12 from the disc's r = 12 trace. The disc's row-A ψ condition at r = 12
gets the Biot–Savart (R∂_r + |m|)ψ_v from strip vorticity, which is the exterior source S gal_bc lacks (654). Then
validate: a multiplier at 1 (phase mode).
