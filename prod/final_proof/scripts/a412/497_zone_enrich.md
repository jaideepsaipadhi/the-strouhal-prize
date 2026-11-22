# 497 — zone + street enrichment unlocked (v97); cost crushed; the remaining blocker is basis conditioning

## Code (gal, every change gated; with the env unset and no X+Z size, behaviour is unchanged)
1. **Z + X allowed.** The refusals are removed in gal_core (Core init and parse) and gal_zone.
   - Enrichment slots inherit their element's band through ZoneLayout's `_dof_elems`, which already read `enr_local`.
   - `_residual_zone` now applies the inactive-slot identity rows.
   - test_zone_P2's refusal case is commented out accordingly.
2. **Per-k slot activity** (`GAL_ENRICH_KMINW = w`).
   - A slot is active at harmonic k only if every element it lives on is at least w wavelengths of Re κ_k wide.
   - Otherwise its functions are zero at that k and its rows are the identity. This generalises ENRICH_SPEC's "k = 0 inactive" to any k.
   - Implemented in: basis `kinact` / `eval` / `eval_all`; `Core.inact_slots` / `_identity_rows`; gal_jac `_k0_identity` and both block assemblers.
   - With KMINW set, elements are selected by the largest κ_k, so short elements are enriched only for the high harmonics that need it (496: k ≥ 3).
3. **Radial cap** (`GAL_ENRICH_RMAX`): enrich only elements with b ≤ RMAX.

Checks:
- Jacobian against a central finite difference of the residual: rel 8–9e-11 for plain, Z, X, X+Z, and X+Z with per-k gating (k = 1 inactive, k = 2 active). Inactive rows of R and J are exactly 0.
- Tiny orbit (Re 65, 6,10,16,2,G40:15,Z54.4:12) with all slots gated off reproduces |R| = 4.706e-9 and converges at it 0.
- Regression: 84 passed, 4 failed. The same 4 fail without my changes; they compare against stale reference copies, plus one OOM.

## Cost (pc_memory_gb, production estimate incl. parent and Krylov)

| size (K = 10, M = 128) | L | estimate |
|---|---|---|
| Lg6: G12:7, Z~40:48, f64 | 277k | 4.9 GB |
| + X8 (w 0.2), RMAX 47, **Z kept**, f32 PC | 303k | **4.4 GB** |
| + X8, no zone, f32 | 469k | 6.7 GB (PC) + parent |
| 496's assumption (no zone, f64) | — | 12–16 GB |

So zone + enrichment + f32 LU (k = 0 kept in f64, `GAL_PC_K0_F64`) fits on this box, below Lg6's own footprint.

## Blocker: conditioning of the enriched basis
- Tiny case, enrichment active: the start residual of the enrichment rows is large (k = 2: 2.4). Then GMRES stays at rel ≈ 1.00 for 300 iterations.
- The *previously supported* unzoned X path does the same (0.995), so this is not caused by the zone change.
- Gram condition on the enriched elements: 1e15 (k = 2) and numerically singular (k = 1), against 2e9 for the polynomial basis. The PU enrichment functions e^{iκ(r − a)}·N are nearly in the polynomial span wherever κh/2π is O(1). An f32 LU of such blocks is meaningless, and even f64 is marginal.

## Fix (mathematical): stable enrichment
Use the stable-GFEM construction. On each enriched element, replace the enrichment function g_k N by (g_k − I_p g_k) N, where I_p is the element's degree-p interpolant of the phase g_k = e^{iκ_k(r − r₀)}.
- The enriched functions then vanish wherever g_k is polynomially representable. They carry only the part of the phase that the polynomials miss, and the Gram condition becomes O(poly cond) × O(1).
- The basis already has a partial version: the 'R' ramp spec, G = g − T₂[g], subtracts a degree-2 Taylor polynomial. The full fix is the same code with T₂ replaced by the degree-p interpolant.
- Per-k gating (above) is still useful: harmonics with κ_k h/2π < w gain nothing and are switched off.

Next: implement I_p-subtracted enrichment in `_enr_combine`/`_enr_piece`. Check the Gram condition and FD Jacobian, then the tiny Newton with enrichment active, then the Lg6 seed at production size.

## Update: stable enrichment works (`GAL_ENRICH_SG=q`)
On each enriched element the phase g = e^{iκ_k(r − r₀)} is replaced by g − I_q g. I_q matches g, g′, g″ at both nodes plus Chebyshev interior points, so G vanishes to second order at the nodes and PU continuity is kept. This is implemented in `_phase_derivs` via `_sg_poly`.

Per-element normalised condition, tiny size (p = 10; polynomial-only basis 1.5e3):

| SG | k = 1 max / median | k = 2 max / median |
|---|---|---|
| off | 6.6e12 / 2.5e12 | 9.6e10 / 1.0e8 |
| 10 | 4.4e9 / 1.7e4 | 2.0e8 / 1.5e4 |
| **14** | 1.5e8 / 1.9e3 | 1.6e7 / 1.9e3 |
| 22 | 7.6e7 / 2.5e3 | 8.1e6 / 2.1e3 |

Tiny Newton (Re 65, X+Z, KMINW = 1, SG = 14, f64 PC):
- Without SG, GMRES stalled at rel 1.00.
- With SG, |R| went 0.21 → 1.96e-2 (GMRES 6 iterations) → 1.37e-4 (74 iterations), converging. The machinery works end to end.

## Production attempt (6,10,128,10,G12:7,X8:-0.44:w0.2,Z~40:48; SG 14, KMINW 1, RMAX 47)
Setup:
- Elements [8, 12] … [39, 46] are enriched; n = 174 radial, x_len = 303k.
- Harmonics k = 1, 2 are fully inactive, k = 3 is active except on [8, 12], k ≥ 4 is active. This is exactly the 496 diagnosis.
- Lift: resampled at the new quadrature radii, with gal's exact stored values kept at the 338 radii in common. The table interpolation differs by 1.6e-5 there.

Result: it does **not fit this 7.6 GB box**.
- With an f64 PC the parent RSS reaches about 5.1 GB before the PC is built, then the process is OOM-killed. The enriched elements' oscillatory quadrature raises the number of radii from 494 to 745.
- An f32 PC fits, but the bordered Schur complement comes out ≈ 0 (precision).
- Capping enrichment to k ≤ 6 reduces the radii only to 672.
- Need: about 10–12 GB for the f64 run. That is the one remaining practical item; there is no mathematical blocker left on this route.
