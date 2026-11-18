# 396 — C_S (Stokes regularity on the exterior of the unit disk), float evaluation

Status: 2026-11-18. FLOAT (IND). The arb version is owed. Script: cs_float.py (per angular mode m, coupled (ψ, ω) finite differences on a wall-clustered radial grid,
ψ = ψ′ = 0 at r = 1 and r = R; wall vorticity as a linear functional of the data g = ∇^⊥χ; sup by a Gram solve).

Quantity: ρ(m, k) := sup_g ν²·2π|m||ω_m(1)|² / ‖g‖², i.e. (ν‖∇p‖/‖g‖)² mode by mode (393 §1), for (ikΩ + νA)u = Pg, ν = 0.04, Ω = 0.3825.

| m | 1 | 4 | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|---|---|
| k = 60 | 0.030 | 0.118 | 0.396 | 0.512 | 0.52 | 0.52–0.53 | 0.53 |
| k = 200 | 0.016 | 0.065 | 0.246 | 0.413 | 0.509 | 0.526 | — |

The values are increasing in m and saturate at ≈ 0.53 (the half-plane limit, as expected for m ≫ √(kΩ/ν)), and decreasing in k. Grid check (N = 600 → 900) agrees to ~1–2 %.
Take **sup ρ ≤ 0.55 (IND)**. Then:
  ν‖∇p‖ ≤ 0.74‖g‖;  ν‖Δu‖ ≤ √(1 + 0.55)‖g‖ = 1.245‖g‖;  ν‖∇²u‖ ≤ 1.245‖g‖ + 2ν‖∇u‖ ≤ (1.245 + 2ν/√(2νk_cΩ))‖g‖ ≈ 1.30‖g‖  (k_c = 60).
**C_S ≈ 1.3 (IND):** O(1), as the Stokes-layer heuristic predicted. 392.2's tail × tail constant is therefore finite and moderate.
To make it rigorous: an arb version of the same per-mode functional (the exact Bessel K_m solution replaces the finite differences), plus a large-m asymptotic bound for
m > 256. The saturation in m makes a uniform tail bound straightforward.
