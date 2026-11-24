# 507: the Lz12m environment found; Ω is insensitive to the lift representation

## The missing setting
Lz12m/ck3 was solved with `GAL_BC_G=/tmp/Lg6/g_used.npz`. That is the outer-boundary correction (gA, gB on rows A/B at r=R) from the lifted gal↔W loop iterate Lg6 (Nov 21), built from the W solution of that loop (Lw6).

Residual of Lz12m/ck3 under the documented env plus each g:

| GAL_BC_G | \|R\| |
|---|---|
| none | 0.52 (all in r=R row A, k=0,±1) |
| Kg0 / Kg1 / Kg2 / Fg3 | 2.1e-3 |
| Lw6/g | 3.4e-4 |
| **Lg6/g_used** | **1.137e-6** (= the recorded value) |

The doc 506 conclusions about Ω drift (and the "Lz12m not reproducible" note) came from runs missing GAL_BC_G. gal_newton now stores every GAL_*/LIFT_* env variable and the lift file's sha256 in the orbit meta.

## Polynomial (global C³) lift, correct env
Newton from Lz12m/ck3, lift /tmp/lift12p_z9_m128_poly.npz, GAL_BC_G=Lg6:

| it | \|R\| | Ω | Cd |
|---|---|---|---|
| 0 | 6.1e-2 | 0.3831331428 | 1.405195 |
| 1 | 4.1e-3 | 0.3831455578 | 1.405196 |
| 2 | 4.2e-5 | 0.3831311750 | 1.405194 |

Stopped there (step-3 GMRES slow). Iterate in /tmp/Lp1/orbit.npz.

- Ω changes by 2.0e-6 (5e-6 relative), Cd by 1e-6. **The orbit is insensitive to the lift's sub-element representation.** The consistent lift is therefore free to use, and it makes ū exactly polynomial per element, which is what the exact radial quadrature of doc 506 needs.

## What the provenance finding means for coupling
- gal's outer rows still carry the g from the old W (Lw6), while the latest W (Wk24) was solved against Lz12m. The coupled fixed point is not closed: g must be regenerated from the current W and gal re-solved, iterating until g and the orbit stop moving.
- The machinery exists: the cp*/h*/r*/s*/L*/F*/K* loops of Nov 19–22. It has not been run since W gained the overlap zone, HSPLIT and the refined gal.
