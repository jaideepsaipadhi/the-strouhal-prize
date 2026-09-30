# 185 — Residual gap (basis-independent measure) and I2 (k = 0 exterior data class)

## 1. A basis-independent continuum residual: scripts/strongres3.py
For a finite Galerkin field x̄ (piecewise-polynomial C² radial × Fourier), F(x̄) is computed with the FULL (untruncated) products
(K_out = 2K, M_out = 2M), so it is the exact continuum residual of x̄ (up to rounding, quadrature and the r = 100 closure). It is
measured in the NK data norm L² mod gradients, ‖PF‖ = sup_φ ⟨F, ∇^⊥φ⟩/‖∇φ‖, in WEAK form (no derivative of F: the strong residual of
a C² piecewise polynomial carries node distributions — the strong-curl version strongres2.py was Ns-unstable for exactly this reason),
per (k,m) with P1 hats in s = log r, Dirichlet at r = 1, 100. Converges from below in Ns (nested grids): in-space 0.1124 / 0.1181 / 0.1198 (Ns 500 / 1000 / 2000), geometric extrapolation ≈ 0.1205; tails Ns-stable. FLOAT, IND. Notes: pol_k16 was solved unforced (f = None; to confirm in meta); an overall √(2π) factor (τ-average) scales all columns equally — absolute values must be rescaled before comparing with 140/161 numbers; Dirichlet φ at both ends drops the m = 0 harmonic field u_θ ∝ 1/r (negligible); the r = 100 closure rows (Galerkin boundary_rows) are not in this measure, so part of the r ≥ 20 tail may be closure-layer mismatch — check with the tail restricted to r ≤ 50 (OPEN).

**pol_k16 (16,10,48,16, Galerkin |R| = 4.8e-11):**
| truncate x̄ to | ‖PF‖ in-space (|k|≤16, |m|≤48) | tail |m| > 48 | tail |k| > 16 | total |
|---|---|---|---|---|
| K=16, M=48 (as is) | 0.118 | 0.271 | 7e-8 | **0.296** |
| K=8, M=48 | 0.118 | 0.271 | 0 | 0.296 |
| K=4, M=48 | 0.122 | 0.271 | 0 | 0.297 |
| K=16, M=40 / 32 / 24 | 0.344 / 0.402 / 0.507 (incl. products) | — | — | 0.345 / 0.402 / 0.507 |

Findings:
1. 140/161's Y is by construction a test-space seminorm (Riesz representer on span{Aφᵢ}, ≤ ‖f‖_{L²(w_Y)}, 140 §1); the NK argument needs
   ‖PF(x̄)‖. Galerkin |R| = 4.8e-11 vs continuum ‖PF‖ ≈ 0.30 (unrescaled). The replacement must carry 140's k = 0 weight r^a to be comparable.
2. Time truncation is not the current bottleneck (K = 4/8/16 agree to 3 digits under a 0.3 spatial floor; |k| > 16 tail 7e-8). Whether K
   binds at budget level (7e-8 is 3–4 orders above 161's budgets) is UNTESTED.
3. **The residual is spatial**: angular tail 0.27 (dominant, r ≥ 20) + in-space 0.12 (radial/under-resolved wake at p = 10).
   Its decay with M on this orbit is slow (0.51 → 0.40 → 0.35 → 0.30 for M = 24 → 48): pre-asymptotic; the Oseen-wake half-angle
   √(ν/r) ≈ 0.018 at r = 100 needs M ≳ 150–300 before spectral decay can start. So pol_k16 is many orders above the budget (after rescaling √(2π) and r^a);
   the question is the rate beyond M ≈ 150, which only the pod orbits (M = 160, 270; p = 14) can answer.
4. **Decisive pod measurement (cheap, no PC):** strongres3.py on the pod's M = 160 and M = 270 stage-2 orbits, with truncations
   M = 120/160/200/270 and the p-dependence (16,14 vs 16,10 prolonged). Commands in POD_PENDING.md. Memory ≈ 3 GB at M = 270 (chunk 400).
5. Certification: F(x̄) is exact and finite, but ‖PF‖ is a sup over an infinite-dimensional space — the hat-space value is only a certified
   LOWER bound; a certified upper bound needs an explicit inverse/duality argument (e.g. solve the 1-D Dirichlet problem per (k,m) with
   a posteriori error, or Galerkin-orthogonality splitting).

## 2. I2 — k = 0 exterior with H⁻¹ (divergence-form) data (scripts/y_direct2.py dcl SPH)
Exterior block x at k = 0, stream partition, data norm ‖ψ_f‖_{L²} (H⁻¹), truncating the data at XRMAX:
| data / out | grid | XRMAX 45 | 60 | 75 | 100 |
|---|---|---|---|---|---|
| L² / L² (182) | N96 | 14.2 | 20.2 | 24.3 | 27.1 |
| H⁻¹ / L² | N96 | 9.99 | 11.25 | 11.64 | 11.83 |
| H⁻¹ / L² | N192 | 4.16 | — | 7.52 | 8.49 |
| H⁻¹ / H⁻¹ | N192 | 6.36 | — | 11.47 | 12.94 |
- **The grid is not converged** (XRMAX 45: 9.99 on N96 vs 4.16 on N192, ×2.4), so the N96 'saturation' is not evidence. On N96 the H⁻¹-data response saturates (increments 1.26, 0.39, 0.19); on N192 it still grows (3.35 then 0.97 per step) though
  decelerating. The L² column also decelerates. The SPH data norm is ‖ψ_f‖ before the XRMAX cut, so the data class changes with XRMAX. **Inconclusive**: the orbit's mean flow exists only to r = 100, so the data radius
  cannot be pushed far enough to distinguish log-growth from saturation.
- What would decide it: a mean flow on r ≤ 1000 (orbit mean inside 100, Oseen-wake asymptotics outside, matched) and the same
  XRMAX sweep to 1000 — or the analytic route (group A far-wake OU inverse, proved constants at R₀ ≥ 132–200, which lives in a
  similarity-weighted norm, i.e. the hybrid k = 0 norm of 154-I1).
- Structural note: 124/133 already established that k = 0 L² data are inadmissible in the whole plane (log divergence) and that the
  Reynolds-stress coupling k≠0×k≠0→0 has no unweighted-L² bound (133 row 4). H⁻¹ (flux) data are the natural class; the measurement
  above is consistent with, but does not prove, boundedness in that class.

## Status
| item | status |
|---|---|
| comparable residual measure | **BUILT** (strongres3.py, weak L² mod gradients, converging from below in Ns, IND; lower bound only) |
| K ≈ 20 requirement | not the bottleneck now; binding at budget level UNTESTED |
| radial / angular resolution | **MEASURED on pol_k16: 0.30 continuum residual**; decisive pod measurement on M = 160/270 queued |
| certified residual | route identified (finite exact object; dd/arb weak assembly to add) |
| 161 budget | its Y is a test-space seminorm by construction; must be re-posed on ‖PF‖ with 140's r^a weight |
| I2 | H⁻¹ data: grid not converged (N96 vs N192 ×2.4) — INCONCLUSIVE; needs grid convergence and a mean flow beyond r = 100 |

Referee 185: §1 method ACCEPT with fixes (applied); headline AMEND (applied); 'K≈20 dissolved' REJECT (withdrawn); §2 AMEND (applied); certification wording AMEND (applied).
