# 548 — Wall slaving: static no-slip compatibility is rank 1 per m and is removed exactly at t = 0. After one time step the wall layer leaves that subspace, and probing separation fails (87%). The no-slip non-locality is now the main obstacle to probing.

## Static structure (wall.py, wall2.py)
Per angular mode m, the map from a prescribed vorticity profile to the vorticity of its no-slip Galerkin stream function, minus the prescribed
profile, is **rank 1**: σ₁ ≫ σ₂ ≈ 0.08 (the projection floor), for every m tested (0–256). The amplitudes:

| m | 0 | 1 | 2 | 3 | 5 | 10 | ≥ 20 |
|---|---|---|---|---|---|---|---|
| σ₁ (wall part) | 4.7e3 | 2.1e2 | 6.6 | 1.5 | 0.51 | 0.069 | ≤ 2e-3 (floor) |

- For m ≥ 5 the functional is the harmonic moment ∫ω r^{−m} r dr (fit residual 5e-4–3e-3).
- For m ≤ 2 the outer boundary enters (the m0free/outer conditions of the truncated disc): the distortion is global, including an interior part.
- **Slaving at t = 0 (wall3.py):** subtract c_m·G_m, with G_m the full rank-1 field (all radii) and c_m fitted on the edge region
  (r < 1.2 ∪ r > 46.5). The content of single far vorticity bumps outside their footprint drops from **98% to 0.5–0.7%** (r = 5–21) and to 2%
  at r = 47 (inside the fit region). The floor of about 5e-3 is the radial-bump representation. A C³ profile made it worse, not better.

## After one step (Δt = 0.1, integ7c, colour 0, slaved removal applied to the output)
| column | r | single-column content outside footprint | separation error |
|---|---|---|---|
| 171 | 3.6 | 0.86 | 0.92 |
| 925 | 20.8 | 0.87 | 0.87 |
| 1464 | 44.7 | 0.89 | 0.89 |

**Reading.** The time step's implicit Stokes solve generates wall vorticity as a diffusive layer of thickness √(νΔt) ≈ 0.06. Its radial shape is not the
static Poisson sheet G_m, so it is not removed. The dynamics fills a larger wall subspace, with several radial shapes per m.
- The far-induced part is smooth in θ (m ≲ 20).
- Near-wall columns' own wall content is θ-local.

## Options (gkc)
1. **Richer per-m wall basis, fitted outside the colour's footprints.** Unknowns are about 21 low m × about 10 wall radial dofs; data are the wall
   region outside the near-wall footprints. Overdetermined, and the low-m smoothness separates far-induced from local content. *Plausible* for
   the wall region.
   - The interior global distortion for m ≤ 2 needs the same treatment over the interior, which is ill-posed near the body where bumps are wide in θ.
2. **Remove the outer-boundary artefact.** The m ≤ 2 global distortion is mostly the truncated disc's outer compatibility (an exterior flow has
   none). An exterior-type outer condition (DtN for m ≤ 2) would leave only the wall part. *Worth doing regardless.*
3. **Near-body columns individually, far columns probed.** About 700 columns in r ≤ 10, each a half-period run: about 350 period-equivalents,
   ≈ 4.6 h at 47 s. Far columns are probed. *Fallback; deterministic.*
4. **Velocity–pressure formulation with the wall handled by a boundary integral.** The no-slip condition becomes a 1D (θ) dense operator on the
   wall, about 256 × 256 per time step. It is the wall's non-locality made explicit, and it is cheap. *This is the real fix, but it means changing
   the integrator's formulation.*

## Next
Do 2 (outer DtN for low m) plus 1 (richer wall basis), and re-test. If the one-step separation error does not go below 1e-2, fall back to 3.
