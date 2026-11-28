# 583 — Kelvin circulation from the strip: a double-count fixed (early time now 1e-4), but late-time accuracy is 1–2% and converges only slowly in h

## Double counting (found while chasing the 1–3% circulation error)
The strip's Biot–Savart velocity used all of its grid vorticity, including the region r ≤ R−DOV that is overwritten with disc vorticity. ext_vel also added the potential field of all of the disc vorticity, so the disc part inside the strip grid was counted twice.

**Fix (DECOMP=1):**
- The strip's BS uses only the strip-owned vorticity, r > R_c = R − DOV (strip.bsmask).
- The disc-owned field (r < R_c) enters through its multipoles at R_c: ψ_m(R_c) = ∫ω_m (r/R_c)^m r/(2m) dr, plus the swirl Γ_d(R_c)/(2πr) (ext_vel_dec). This applies at every strip point with r > R_c, the annulus included.
- ANNV, i.e. putting the disc velocity directly on the annulus, without the decomposition is worse and is dropped.

## Kelvin target Γ(R,0) − ΔΓ_strip − (full boundary flux: U z + u′Ω̄ at all four sides), on exact disc states
| | t=1 | t=4 | t=8.2 |
|---|---|---|---|
| exact Γ(R) | 0.4628 | −0.2915 | −0.7163 |
| no DECOMP, x1=400 | 0.4561 | −0.3023 | −0.7015 |
| DECOMP, x1=400, h=0.25 | **0.4627** | −0.2959 | −0.7305 |
| DECOMP, x1=200, h=0.25 | 0.4624 | −0.2968 | −0.7312 |
| DECOMP, x1=200, h=0.125 | — | −0.2927 | −0.7271 |

Early accuracy is now 1e-4. The late-time error is 1.5–2% at h=0.25 and 1.1% at h=0.125: O(h)-slow, with large outflow bookkeeping at x1=200 (lost = 0.10). The floor may be W itself, since W reproduces the orbit's exterior only to ~1% (575/chk.py).

## Status of the m=0 problem
581/582 need Γ(R,t) to ~1e-3. The strip-based Kelvin is 1e-4 at early times and ~1% by T/2, so the strip is not enough for a full period. The options are:
- (a) a conservative strip (finite-volume fluxes; the scheme is currently non-conservative), together with a check on W's own fidelity;
- (b) remove the m=0 problem by an m=0 enlargement. m=0 is radial 1D, so it costs nothing to solve on a much larger disc: an m=0-only radial extension to R₀ ≫ 48, where the wake's m=0 content is computed from the strip vorticity's azimuthal mean.

(b) looks cheap and avoids Kelvin bookkeeping. It is next.
