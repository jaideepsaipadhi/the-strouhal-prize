# 550 — Tightening ε_sep: Δt, footprint, wall basis, a refined radial basis and compact angular bumps all leave a floor of about 3–6e-3. Separation errors also accumulate over segments, so short-segment probing is structurally capped. The honest fallback is direct columns.

## Attempts (one segment; separation error = ‖masked corrected probe − corrected single‖/‖single‖ in its footprint)
| configuration | colours | far columns (r ≈ 18–44) | near body (r ≈ 3) |
|---|---|---|---|
| 549 baseline: Δt 0.1, footprint 6√(νΔt) + 0.1, gal radial basis (4–6 large elements, p = 10) | 61 | 5.5e-3 – 1.2e-2 | 3–6e-2 |
| Δt = 0.05 (H = 0.05 export), same footprint | — | 3.5e-3 – 9.6e-3 | 3.2e-2 |
| Δt = 0.05, footprint 8√(νΔt), trim 0.4 | 53 | 2.3e-3 – 1.4e-2 | 2.4–7.9e-2 |
| Δt = 0.1, footprint 8√(νΔt), trim 0.5 | 69 | 1.5–1.7e-2 | 4.0e-2 |
| **refined radial basis** (integ5 RREF = 1.5 + RWALL, p = 8: 43 elements, nb = 259, nq = 688) | 61 | **1.4e-3 – 1.3e-2** | 3.1–6.9e-2 |
| refined basis + compact angular bumps ((1 − s²)⁴) | 41 | 3.4e-3 – 2.1e-2 | 4.6–5.1e-2 |

- The single-column "content outside footprint after the global fit" stays at **≈ 4–7e-3** in every configuration. It does not scale with Δt,
  so it is not heat leakage.
- At t = 0, with the slaved wall removed, it is already 1–7e-3. **So the floor is static:** the Galerkin projection of the vorticity bump into the
  no-slip stream-function space (ω(Π_{H¹}ψ) ≠ ω_bump, with ringing), plus the rank-1 slaving residual.

## Structural problem: accumulation over segments
K = R·Π_{j=1}^{n_s}Φ_j with n_s = (T/2)/Δt = 82 at Δt = 0.1. A per-segment separation error ε_seg (relative, ‖Φ_j e_i‖ ≈ 1) accumulates to about
n_s·ε_seg in K: **≈ 0.4 at ε_seg = 5e-3.** The Z₁ budget needs ‖A‖·‖M − M̃‖ ≲ 0.1–0.2 with ‖A‖ ≈ 17, i.e. ‖M − M̃‖ ≲ 1e-2. That means
**ε_seg ≲ 1e-4**, about 40× below the floor.
- Longer segments cut n_s but raise the colour count. n_c ∝ (|U|Δt/h)² for Δt ≳ 0.3: at Δt = 1, footprint ≈ 3.7, n_c ≈ 240, about
  120 period-equivalents.
- The static floor applies per segment either way, unless the columns are redefined, which they can be: see option 2 below.

## Options
1. **Direct columns (no probing):** 1529 half-period runs at about 25–50 s each (47 s per period at nb = 177, about 2× on the refined basis).
   **≈ 10–40 h.** Deterministic and simple. Overnight on this machine in pieces, or trivially parallel on more cores.
2. **Redefine columns as their own Galerkin images.** The static floor is not an error if column i *is* Π(bump_i) with its slaved wall part, i.e.
   the band is spanned by exactly representable fields. Then the only remaining issue is genuine leakage, which was ≲ 1e-3 per Δt = 0.1 in the
   t = 0 vs one-step comparison. This needs the footprint test re-posed on Π(bump) states, not on the ideal bumps. *Untested; this is the next
   thing to check.*
3. **Hybrid of 1 and 2:** probe only the far field, where ε is smallest, and run r ≲ 10 directly (445 columns, about 3–6 h).

## Recommendation
Test option 2 first. It is a reinterpretation, not new machinery. If one-step leakage beyond the footprint for Π(bump) states is ≤ 1e-4, probing
survives. Otherwise go with option 1 (direct columns, ≈ 10–40 h) as the deterministic route.
