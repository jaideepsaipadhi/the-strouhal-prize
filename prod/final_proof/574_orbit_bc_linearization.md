# 574 — The orbit's outer BC, linearised: Laplace row A + Oseen row B + a W-coupled inhomogeneity. Coupled map built (integ9c OSEEN/ABC + couple_abc.py). Phase-mode test: Rayleigh μ ≈ 1.001, but the near-body shape defect is 10%.

## What gal imposes at R (gal_bc.boundary_rows)
For each harmonic k and m≠0, gal imposes three rows:
- **row A**: R ψ_r + |m| ψ = [k=0: 2R sin^ + R s_src D] − gA_k. This is the Laplace (potential) DtN for ψ.
- **row B**: R(ω_r − X_k(Ω) ω) = −gB_k. This is the Oseen vorticity DtN at frequency kΩ, and it applies to m=0 too (GAL_BC_M0=DTN).
- m=0: the ψ-flux row is left free.

gA and gB are the W exterior-defect corrections: data from the wake solve, so in the coupled problem they depend on the orbit.

**So the linearization of the orbit is not a homogeneous disc problem.** δgA and δgB are the exterior (W) response to the perturbation. A homogeneous closure cannot have ∂_t x̄ as an exact eigenvector, because ∂_t gA ≠ 0. That explains why 571/573 found O(5–40%) phase-mode defects under every closure, and why "fill" in CVEC modes overwrote v's own ψ(R) (|u| 1.08 → 2.44 at t=0.1).

## Implementation
**integ9c.c, OSEEN=R:** row B to leading order in 1/λR, λ = 1/(2ν), with μ = λ + s/(2νλ) = λ + ∂_t:

  ω_r = λ(cos θ − 1) ω − ω_t

This enters the weak form as νR⟨ω_r + (m/R)ω, φ⟩_R:
- the diagonal part c_m v0 lapRᵀ, with c_m = m − R/(2ν), goes into the implicit solve by Sherman–Morrison;
- the cos θ part, (R/4)(ω_{m−1} + ω_{m+1})(R) v0, is explicit;
- −ω_t becomes Mass += −νR v0 lapRᵀ, also by Sherman–Morrison.

**ABC=table:** affine row A for all m≥1, y_p = s·y + q_m(t). It adds T^T X e_p q to every solve and x_p += q̇ or q. A zero table reproduces the plain run exactly.

**couple_abc.py:** Picard iteration between the disc and the strip.
- Disc → strip: the overlap vorticity, and the exterior potential field of the *disc vorticity only*, ψ_d,m(R) = ψ_m(R) − ψ_ind,m(R).
- Strip → disc: q_m = 2ψ_ind,m(R)/v0p, where ψ_ind,m(R) = (1/2π)∫ζ (R/r′)^m e^{−imθ′}/(2m) is the exterior vorticity's induced ψ.
- The strip is initialised with the phase mode's exterior part ∂_t ω_W.

The Picard iteration converges geometrically: |dQ|/|Q| = 2.0, 0.29, 0.044, 7.8e-3, 1.6e-3.

## Phase-mode test (T/2, R48M176, compared with ∂_t x̄(T/2))
| model | defect r<10 / 20 / 30 / 40 / 48 | Rayleigh μ (r<20) |
|---|---|---|
| old (integ6c) | 0.057 / 0.031 / 0.025 / 0.035 / 0.096 | 0.9960 |
| coupled (dtn1 + OSEEN + ABC, 5 sweeps) | 0.101 / 0.080 / 0.079 / 0.106 / 0.129 | **1.0014** |

The multiplier is now right to 1.4e-3, but the eigenvector shape is worse. Remaining inconsistencies, in order of suspicion:
1. Row B is still homogeneous. δgB, the exterior vorticity's trace correction, is not fed back.
2. The leading-order Oseen X: the full symbol has the Rm and −1/2 terms and higher s-terms.
3. The m=0 flux/circulation row.
4. The strip versus W: the strip covers only |y|≤12, and the base gradient beyond is W's.

Next: feed δgB from the strip's ζ trace and check whether the shape defect falls.
