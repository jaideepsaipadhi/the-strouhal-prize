# 489 — integrator stages 1–2 (float): stepper, multipliers, trajectory defect

Scripts: `integ1.py` (stepper + Floquet multipliers), `integ2.py` (Hermite trajectory + defect evaluator).

## Stage 1: the stepper
- Linearised vorticity about the orbit. Chebyshev in r on [1, RO], using a blended quadratic map clustered at the wall; Fourier in θ.
- Wall conditions ψ = ψ_r = 0 are enforced exactly per Fourier mode by the influence-matrix method.
- The orbit enters through its harmonics |k| ≤ KO.
- **Time scheme: SBDF2.** The diffusion is implicit and L-stable; advection and coupling are explicit, extrapolated as 2N_n − N_{n−1}; the first step is backward Euler.
  - CN + AB2 was unstable: about 10¹⁵ growth per period, with the same growth per step at every dt.
  - Cause: CN maps the stiff wall-vorticity mode to −1, so that mode flips sign every step, and AB extrapolation amplifies the flip.
  - The validated integrator must use an L-stable implicit part.
- **Bug fixed:** `period_map` given a real array dropped the imaginary parts of the Fourier coefficients on every step, because `empty_like` produced a real buffer.
  - The eigs path always passes complex input, so the multipliers below are unaffected.
  - The early stability tests ran on the corrupted path; they were redone in effect by stage 2.

## Multipliers (RO = 40, sponge on [30, 40])

| setup | leading pair | second pair |
|---|---|---|
| floq.py (FD) | 1.013 ± 0.178i | 0.629 |
| 48×128 | \|1.027\| | \|0.6283\| |
| 64×192 | \|1.038\| | \|0.6264\| |
| KO = 6 instead of 4 | no change | no change |

- The second pair agrees with floq.py to about 1e-3.
- The leading pair is an artefact of truncating the domain and damping its outer band, in both codes. The exact neutral multiplier 1 is absent, because the orbit does not satisfy the damped, truncated equations.
- The neutral multiplier can only be checked in the certificate's own setup: the Dirichlet zone r < 15 plus the coupling. That check moves to stage 4.

## Stage 2: trajectory and defect
- Piecewise cubic Hermite interpolation in time through (w_n, f_n), with f_n the exact right-hand side at t_n.
- The wall vorticity of the interpolant is a Lagrange multiplier: at every sample time it is chosen so the defect keeps ψ_r(1) = 0. Without this, a wall-row error spreads through the global Chebyshev Laplacian.
- Defect d = w′ − νΔw − N(w, t), sampled at s = ¼, ½, ¾ of each step.

Results, at 48×128 after one settling period:
- SBDF2 scheme residual: 2e-13 (consistent).
- Relative defect:
  - 8.1e-5 at dt = 0.01;
  - 2.0e-5 at dt = 0.005.
  - So the defect scales as O(dt²). It is set by the global error of the SBDF2 nodes, not by the cubic interpolation.
- θ-aliasing: the part of U·∇w beyond the kept modes (measured on a 3/2-padded grid) is 5e-4 relative. It already dominates the time defect at dt = 0.005.

## Consequences for the validated version
1. **Time.** The node error, not the interpolation, sets the defect. A low-order node sequence would need dt of about 1e-4 to reach defect ~1e-8. Better to correct the nodes with a few spectral-deferred-correction sweeps per step (Gauss–Lobatto in time, high-order polynomial per step). Then the defect is set by the interpolation degree. The same polynomial is what the rigorous norm bound acts on.
2. **θ.** The product tail must be either kept (padded product, so the representation grows by the orbit's K harmonics) or bounded as part of the defect. At 5e-4 it must be kept. Raise NT, or treat the 2/3-filter loss explicitly.
3. **r.** At RO = 40 the near-wake spacing at r ≈ 10 is about 1, which is under-resolved for ν = 0.04. The certificate zone is r < 15, which is where the validated run lives anyway.

## Stage 2b: spectral deferred correction (`integ3.py`)
Setup:
- Domain r ∈ [1, 15] with Dirichlet w = 0 at r = 15 and no sponge. This is the certificate zone; the coupling comes in stage 4.
- Gauss–Lobatto collocation in time with M nodes per step H.
- The trajectory on each step is the Lobatto polynomial. Its defect is evaluated exactly at off-node points, with the wall vorticity as Lagrange multiplier.

Sweeps:
- Plain IMEX-Euler sweeps converge slowly because of the stiff diffusion: the defect at H = 0.04 is only 1.6e-4 after 7 sweeps.
- The LU-trick preconditioner (Weiser) fixes this. The implicit part uses Q_Δ = Uᵀ from the LU factorisation of Qᵀ, with one Helmholtz/influence solver per node.

Relative defect (48×128):

| H | M | K | mean | max |
|---|---|---|---|---|
| 0.04 | 5 | 3 | 1.3e-4 | 1.7e-4 |
| 0.04 | 5 | 6 | 7.2e-8 | 9.8e-8 |
| 0.04 | 5 | 10 | 2.1e-8 | 4.1e-8 |
| 0.04 | 7 | 10 | 4.3e-8 | 6.2e-8 |
| 0.02 | 5 | 10 | 8.5e-9 | 1.8e-8 |

- The floor is about 1e-8, roughly 3000× below SBDF2 at the same cost per unit accuracy.
- Cost: about 0.4 s per step at H = 0.04, K = 6, which is about 3 min per period at 48×128 in float.
- The floor barely moves with M. The likely cause is the unsettled high-m start (the run is only 1.6 time units long), not the time degree; this needs checking on a settled state.
- The θ product tail (5e-4) is now the dominant error. Stage 3 must either pad the product into the representation or carry it as part of the defect.
