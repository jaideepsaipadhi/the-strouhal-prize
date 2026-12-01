# 688 — Build step 3: disc (r ≤ 12) + near-wake strip coupled as one linear periodic system

Unknowns z = [disc coefficients c (3,589), strip ω (925), strip ψ (925)], Crank–Nicolson with algebraic rows,
128 steps per period, block of 8 random vectors propagated, block-Krylov Ritz on the period-to-period iterates.
Coupling (cpl_setup.py, cpl_step.py):
- disc row A (j = 16, m ≠ 0): 12ψ′ + |m|ψ = (R∂_r + |m|)ψ_v, with ψ_v the Biot–Savart field of the strip vorticity
  (the exterior source 654 found missing). Row B: the free-Oseen outgoing condition, as before;
- strip inflow x = 12: ω = disc ζ at r = 12 along θ = atan(y/12);
- strip ψ: Δψ = −ω inside the box (sign bug fixed: the first version had Δψ = +ω).

v1 (strip ψ = 0 on the box): Ritz (7 blocks, residual 4e-5): μ = 1.193, **1.010 − 0.055i**, 0.74, 0.62.
A multiplier near 1 appears (the phase mode, 5.6% off), which 679's free-Oseen closure lacked: the coupling works in
the right direction. But μ = 1.19 is a spurious unstable mode peaked at the strip inflow (x = 12, y ≈ 0).
v1b (strip ω on the inflow column removed from the Biot–Savart source, to avoid double counting): μ = 1.35, 0.87; the
phase mode is lost. So double counting was not the cause.
Diagnosis: the strip's ψ = 0 box condition ignores the disc-induced stream function. The strip production
u′·∇Ω_b near the inflow then uses the wrong velocity, and the loop disc ζ → strip ω → (wrong ψ) → Biot–Savart back to
the disc amplifies.
v2 (running): strip ψ on the box boundary = exterior-harmonic continuation of the disc's ψ_m(R)(R/r)^{|m|} + the strip's
own Biot–Savart (cpl_bc.py). This makes ψ globally consistent across the interface.
Success criterion: a multiplier at ≈ 1 (phase mode) and no spurious |μ| > 1.
