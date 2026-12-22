# 887 — k ≤ 3 deflated PC: ρ(E) ≈ 0.84, ‖E³²‖ ≈ 0.084 < 1

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

Follows doc 886 (same PC: exact blocks k = 0..3, deflated GS PD with 40-dim FOM correction, bordered DF, H¹ norm).

## Spectrum of E (30-step Arnoldi in the H¹ inner product)
Top |Ritz| at j = 30: 0.8377 (pair), 0.754 (two pairs), 0.726 (pair). Stable from j ≈ 20 on (0.827–0.842).
So ρ(E) ≈ 0.84 < 1. The ‖E¹⁶‖ = 1.58 of doc 886 is a non-normal transient, not instability.

## Neumann degree d = 32
| it | ‖E³²‖ (power iteration on (E³²)*E³², warm-started from the E¹⁶ top singular vector) |
|---|---|
| 0 | 0.0803 |
| 1 | 0.0839 |

Hence for 𝒜₃₂ = Σ_{j<32} E^j P_b we get ‖I − 𝒜₃₂·DF_k≤3‖ ≈ 0.084 on the truncated k ≤ 3 problem.
Transient factor ‖E³²‖/ρ³² ≈ 0.084/0.0035 ≈ 24.

## Status / caveats
- These are floating-point power-iteration estimates on the truncated harmonic set; not yet an enclosure.
- k = 4..10 not included (RAM/disk). Going k ≤ 2 → k ≤ 3 moved ρ from 0.69 to 0.84; whether ρ stays < 1
  as harmonics are added is the open question. The tail k ≥ 4 is weakly coupled to k = 1 (decaying orbit
  harmonics), so the deflated-GS structure should carry over, but this is not measured.
- Cost: d = 32 means 32 PC+J applies per 𝒜 apply; fine for a verification but not cheap.
