# 886 — Coupled bordered measurement on k ≤ 3 (exact blocks k = 0..3)

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

Setup: same as doc 884, harmonic set extended to KS = (0,1,2,3), exact inner/pressure
blocks for every k in the set (per-k checks ‖(I−PJ₀)u‖ ≤ 1.4e-6). Bordered DF, H¹ (doc-510) norm,
power iteration on (E^d)*E^d with E = I − P_b·DF.

## Plain Gauss–Seidel PD (no deflation)
| d | ‖E^d‖ |
|---|---|
| 1 | 7.32 |
| 16 | 3.65e4 (steady over 3 iterations) → ρ(E) ≈ 1.93 |

Diverges: M = A₁⁻¹C₁A₀₂⁻¹C₂ has unstable eigenvalues.

## Ritz values of M (k ≤ 3, 40-step Arnoldi, converged)
1.666, 1.666, 1.616, 1.41, 1.217, 1.217, 1.166, 1.166, 0.871, 0.871
→ 8 eigenvalues with |λ| > 1 (k ≤ 2 had fewer, top 1.66).

## Deflated PD (FOM correction on the 40-dim Krylov space)
| d | ‖E^d‖ | iterations |
|---|---|---|
| 1 | 5.28 | 5.28 (it 4) |
| 16 | 1.582 | 0.00057, 1.566, 1.582 |

## Assessment
- Deflation removes the divergence (3.65e4 → 1.58), but ‖E¹⁶‖ = 1.58 > 1, so Z₁ < 1 is NOT
  achieved on k ≤ 3 with d = 16. Compare k ≤ 2: ‖E¹⁶‖ = 0.085.
- ‖E¹⁶‖^{1/16} = 1.029 is only an upper bound on ρ(E); it cannot tell whether ρ < 1 with a large
  transient or ρ ≥ 1 from incompletely deflated unstable modes of M.
- Adding k = 3 roughly 20× worsens the d = 16 norm. Extrapolating to K = 10 with this PC is not credible.
  The coupling between the k = 1 block and the rest (C₁, C₂) must enter the preconditioner more directly:
  a larger deflation space, or a block-coupled solve in place of GS, before going past k ≤ 3.
