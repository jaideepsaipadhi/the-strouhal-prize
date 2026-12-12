# 845 — The production coupling map in jax: lateral data and closure rows reproduced to round-off

scripts/a412/cpl_jax.py ports couple.py (HMODE c, production recipe: RP 48, X0W 36, EM 8, KW 6, RHS 42/45/48, HD 1, MH 12, NR 240 × NT 512, LATMODE neu, LATGAL 1, trace on 9 Chebyshev radii × 708 angles) as jax functions of:
- **P:** gal point values at the H circles (3 × 256), at the kept BS quadrature points (120,660), and at the 70 lateral nodes inside r < 48;
- **y_p:** the WPREV W state (BS and H sources: 10,988 mean sources plus 379,824 resampled street sources);
- **y:** the current W state (strip blend in the traces);
- **D:** the drag.

The geometry and all fixed weights are built in numpy exactly as in couple.py. The only state-dependent pieces are linear combinations, so the map is affine and jax gives the tangent and the transpose.

Forward check against the production round on /tmp/R48M176d/orbit.npz (WPREV = cplW176c/w.npz, W = cplW176d/w.npz):

| output | max diff | max |ref| |
|---|---|---|
| LAT φ | 1.6e-12 | 0.77 |
| LAT φ_y (Neumann data, FD in y) | 4.5e-9 | 9.6e-3 |
| LAT ψ₁, ψ₂, ψ₃ | ≤ 1.4e-14 | 1.9e-2 … 3e-5 |
| g_A, k = 0..3 | 1.9e-11, 1.3e-13, 3e-15, 3e-15 | 6e-2 … 4e-3 |
| g_B, k = 0..3 | ≤ 1.5e-16 | 5e-4 … 1.5e-5 |

This confirms the production recipe (WPREV = round c) and that the closure rows match gal_bc.Closure.dense_blocks plus the k = 0 drag/sin source. Cost: 4.4 min to sample the gal points (forward check only; the tangent uses gpts.E, 844), 16 s for the lateral data, 70 s for g.

Remaining for Γ:
- the inflow and nudging data (direct point samples, trivially linear);
- D (wall functional, linear in c);
- Ω;
- assembly of Γ = ∂g/∂(c, Ω) through prep → W tangent (843) → post, including the W self-coupling in the fixed point (WPREV = W);
- dot tests of Γ and Γᵀ.
