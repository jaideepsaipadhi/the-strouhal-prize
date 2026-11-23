# 498 — memory/speed crush for gal, and what actually fixes Y

## Engineering (gal, all opt-in)
1. **Block-tridiagonal LU for the Oseen PC** (`GAL_PC_BLOCKTRI=1`, gal_btlu.py).
   - With bm = 1 the per-k matrix couples only m and m ± 1, so block LU in m has no fill.
   - Storage is 3Σ_m n_m² per k. Dense LAPACK inside the blocks, no sparse index arrays, no assembly transients.
   - Equal to SuperLU to 4e-10 on the tiny case; build 3× faster.
   - On the enriched production PC: peak 4.2 GB, against more than 5.6 GB (OOM) for SuperLU.
   - Works in f32 (`GAL_PC_DTYPE=f32 GAL_PC_REFINE=1`, k = 0 stays in f64) once the band check is structural. With SuperLU, f32 failed (Schur ≈ 0).
   - The memory model knows about it (pc_memory_gb).
2. **Enriched residual/Jacobian on live columns** (`GAL_ENR_LIVE`, default on).
   - Only the columns alive on a quadrature chunk are used, and harmonic −k comes from +k (Ar(−k)[m] = conj Ar(k)[−m]).
   - Jacobian tests are cached per chunk in complex64 (1.1 GB); residual tests stay exact complex128 and uncached.
   - jac_action: 87 s → 6 s. Residual and Jacobian equal the dense path to 1e-16 and 6e-9 respectively.

Net: 29-element meshes with n = 519k run in **4.0 GB** (f32 block LU) at about 6 s per GMRES iteration. Before, 293k was OOM-killed.

## What fixes Y: radial h on [8, 48] and the zone edge, not the phase enrichment
- **Enrichment did not help.** The enriched solve (X8, SG14, KMINW1) converged to |R| = 1.5e-5. The per-harmonic strong residual on [12, 18.77] was unchanged for k ≥ 3, and Y stayed at 1.63e-3. 496's phase diagnosis was wrong.
- **Moving the zone edge 39 → 12 (Z~12:48) helped some.** With only |m| ≤ 48 inside r < 39, the street could not be represented. The seed's residual against the newly active |m| > 48 rows was 1.5. Elements 18–39 halved; [8, 19] stayed bad.
- **h = 2 on [8, 20], then h = 3 on [20, 48]** (G8:2:24:3:48:8, Z~12:48, 29 elements). Checkpoint at Galerkin |R| = 3.7e-4:

| element(s) | η_K before (Lg6) | η_K now |
|---|---|---|
| [8, 12] | 1.15e-4 | 0.5–1.4e-5 |
| [12, 18.8] | 1.3e-3 | 0.2–1.5e-5 |
| [18.8, 46] | 1.5–7e-4 | 2–9e-6 |
| [48, 63] (h = 7.4) | — | 0.9–1.3e-4 |

- Y on r < 48 is about 3e-5. It is now set by the coarse h = 7.4 elements beyond 48, and by the not-yet-converged Galerkin residual.
- **Next:** h ≈ 3 out to R = 100 (about 10 more elements, n ≈ 650k, about 5 GB with f32 block LU), converge, then rerun yest over the whole domain. The θ/t tail term of the estimator is still to add.
