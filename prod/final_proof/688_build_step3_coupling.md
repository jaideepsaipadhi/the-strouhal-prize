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

## v2 result (global ψ continuation on the strip boundary)
Ritz (4 blocks, residual 1.7e-2): **μ = 1.376 + 0.080i** (spurious, again peaked at the strip inflow x = 12, y ≈ −1),
**0.973 + 0.007i** (phase-like mode, 2.7% off 1), then 0.88, 0.77. Block-norm growth per period is erratic
(7.8, 2.5, 1.4, 0.6, 2.3), consistent with an interface instability.
The spurious inflow mode survives all three ψ treatments, so its cause is the INFLOW coupling itself, not the ψ
condition. Two suspects:
(1) ζ_disc at r = 12 is read from the trace ψ″ degree of freedom (c₁₈), which is weakly determined by the Galerkin rows
    there and is handed to the strip as hard Dirichlet data: a high-index DAE loop through S back into the disc;
(2) the sharp line hand-over at x = 12 against the circle r = 12 (they touch only at y = 0; up to 1.4 apart at |y| = 6).
Fix to try next: an OVERLAP hand-over as couple_abc does (DOV): the strip starts at x ≈ 8 inside the disc, the strip
vorticity is relaxed to the disc vorticity over an overlap band with a smooth weight (no hard Dirichlet data, no ψ″
read-out at the edge), and the disc's exterior source S counts only strip vorticity at r > 12.
The phase-like multiplier appearing at 0.97–1.01 in every coupled version (and in no uncoupled one, 679) says the
coupled architecture is right. What remains is the interface discretization.

## v3 (overlap hand-over; cpl_setup3.py / cpl_step3.py)
Strip on [8, 48] × [−6, 6] (1,025 nodes). Strip ω is slaved to the disc ζ evaluated at INTERIOR points for r ≤ 10
(43 nodes, no trace ψ″ read-out). Strip nodes with 10 < r ≤ 12 evolve freely. Only strip ω at r > 12 feeds the
disc's exterior source S and the strip's own Biot–Savart. Strip ψ on the box edge = disc ψ (inside r ≤ 12) or its
harmonic continuation (outside) + strip Biot–Savart.
Ritz (4 blocks, residual 9e-3): **μ = 1.201** (peaked at x = 13, y = 0), 0.822, 0.75 pair; no multiplier near 1.
So the spurious unstable mode MOVES WITH THE HAND-OVER (x = 12 → 13) and survives all four interface treatments.
New prime suspect: **the strip's central differences at cell Péclet number U·h/ν = 1/0.04 = 25 (dx = 1).** In the
strong near-wake shear (x ≈ 10–16, mean axis velocity 0.12 → 0.6), central differencing at Pe_h ≫ 2 has non-physical
growing modes. Stand-alone (x ≥ 12, inflow ω = 0) they were not excited (687: max μ 0.45). Coupled to the disc's
vorticity flux they are.
Next: an upwind-biased (or phase-factored, as in the far field) strip discretization, or dy = 0.25 / dx = 0.5 near the
hand-over, then re-run. Each run is ~55 min.

## v3 with the strip→disc feedback switched OFF (S = 0): the spurious mode is NOT a loop
With S = 0 the system is block-triangular (disc drives strip). Ritz (3 blocks, residual 5e-2, not converged):
|μ| ≈ 1.30 (peak x = 8, y = 0), 1.06 (x = 9), … The unstable mode survives without any feedback. It lives in the
STRIP between x ≈ 8 and 13, i.e. in the strip as discretized there, driven from the slaved disc nodes.
Reading: the strip now starts at the downstream end of the recirculation bubble (mean axis velocity 0.12 at x = 8).
That is the wavemaker region of the cylinder wake: the near-wake there is absolutely, not convectively, unstable
about the mean flow. A strip with free ω there and a crude Biot–Savart (box ψ, central differences at cell Péclet 25)
hosts its own global mode. (687's strip alone started at x = 12 and was stable; v3's starts at 8.)
**Design consequence: the polar/Cartesian hand-over must sit downstream of the wavemaker, where the wake is only
convectively unstable (x ≳ 15–20). The whole absolutely-unstable region must lie in ONE discretization (the polar
disc).** That means disc r ≤ 20 (|m| ≤ 4r = 80: 161 modes × ~45 radial ≈ 7.2e3) plus a strip from x ≈ 16. Total ≈ 8e3,
about 2× the cost per run (≈ 2 h for five periods).
