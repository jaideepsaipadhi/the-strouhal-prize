# 594 — Anderson acceleration does not beat the strip-fill latency, and Arnoldi on the 7-sweep Ψ gives spurious |μ| > 1. Ψ must be converged per application.

## Anderson (AND=4) on the sweep fixed point (Q, A0, z0, emission record, Kelvin series)
| sweep | 3 | 5 | 6 | 7 |
|---|---|---|---|---|
| plain (593) |dQ| | 3.8e-2 | 0.17 | — | 9.9e-3 |
| Anderson |dQ| | 0.19 | 9.7e-3 | 1.2e-2 | 4.0e-2 |

Anderson's final phase-mode defect is 3.8% (plain: 3.3%). The slowness is the transport latency of the strip, not a contraction rate: the strip needs ~4 periods to fill, and Anderson cannot extrapolate a delay.

## Arnoldi on Ψ with 7 sweeps per application (arn_psi.py; stopped at k=7, ~67 min)
| k | Ritz values (residual) |
|---|---|
| 4 | 0.998 (0.20); ±1.118i (0.35) |
| 5 | 1.007 (0.11); 0.19 ± 1.045i (0.25) |
| 7 | −1.157 ± 0.592i (0.26); −0.028 ± 1.155i (0.12); 0.965 (0.09) |

The phase-like real value sits near 1, but **complex Ritz values with |μ| = 1.15–1.30 appear**. The 7-sweep operator is linear (zero start, fixed sweeps), but it is not Ψ. For a generic Krylov vector the exterior fixed point is far from converged after 7 sweeps, and the truncated iteration operator has spurious large eigenvalues.

## Fix
Make each Ψ application exact in its exterior.
- Per outer sweep, solve the strip's periodic response to the current disc trajectory *strip-only*: run the strip 5 consecutive periods with that trajectory repeated (it empties in ~4), taking ~5 × 35 s.
- The emission record and Kelvin series then come from the last of those periods.
- The outer disc ↔ exterior sweeps should then converge at the fixed-exterior rate (×0.05 per sweep, 587–589), so ~4 outer sweeps suffice.
- Estimated cost per Ψ ≈ 4 × (40 s disc + 175 s strip) ≈ 14 min, the same as now but with the iteration actually converged.
