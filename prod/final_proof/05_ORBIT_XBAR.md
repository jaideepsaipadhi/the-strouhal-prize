# 05 — The approximate orbit x̄

## Route (adopted 2026-09-26, after the in-house time-stepper and staged-Newton route failed)

1. **Orbit.** FreeFEM (Taylor–Hood P2/P1 elements, characteristics, one LU factorisation) computes the Re = 65 orbit.
   - Runs A, B and C are validation runs:
     - A is the base run;
     - B has a mesh 1.4× finer and dt/2;
     - C is at Re = 100, as a benchmark check (St 0.163–0.170 allowing for 5% blockage, C_d ≈ 1.33–1.35).
   - Run D uses the domain [−120, 220] × [−120, 120], so it covers the full disc r ≤ 100.
2. **Transfer.**
   - scripts/mknodes.py generates the proof's collocation nodes.
   - export.edp computes ω, and ψ by solving −Δψ = ω with ψ = 0 on the cylinder and exact Neumann data.
   - scripts/ff2seed.py does a least-squares harmonic fit, with Ω chosen to minimise the fit residual. It reports the residual in the proof model, split into wall, interior and ring rows.
3. **Polish.** scripts/newton_ff.py runs Newton directly in the full proof model (ring = 1, wake = 1), with a Newton-homotopy fallback.

## Refereed checks (2026-09-26)
- **Conventions.** The coordinate and sign conventions were verified against potential flow: G_int ≤ 1.5e-8 at N = 72. The advection sign, time sign and ψ-Neumann data are correct.
- **Harmonic fit.** Recovers Ω to 1e-6, with fit residual 4e-12 on synthetic data.
- **Forces.** The FreeFEM force sign and normalisation are correct.

## Open
- **Consistency of the drag row.** The formula D = ν⟨∮(ω_ξ − ω) sin θ⟩ versus C_d is checked by ff2seed's drag-row residual. UNCHECKED.
- **Resolution of x̄.** N72/K8 may be too coarse for Y ≤ ~1e-9, the target in ASM §11. Harmonic decay from ff2seed sets K. The ledger estimate is K ≈ 12.
- **Rigorous residual.** An interval evaluation of F(x̄) is needed (leaf N2).

## Run results (2026-09-27, last 100 time units, lift zero-crossings)
| run | St | period spread | Cd | Cl amp |
|---|---|---|---|---|
| A (base, [−20,60]×[−25,25]) | 0.14419 | 1.3e-3 | 1.46451 | 0.1854 |
| B (1.4× mesh, dt/2) | 0.14507 | 1.7e-3 | 1.45377 | 0.1802 |
| D ([−120,220]×[−120,120]) | 0.13884 | 5.2e-3 | 1.39543 | 0.1675 |
- **B vs A:** St agrees to 0.6% and Cd to 0.7%, so the mesh and time step resolve the flow at this level. INDICATIVE.
- **D vs A:** St is 3.7% lower and Cd 4.7% lower. This is the blockage effect of A's ±25 domain; D is the physically relevant run.
- **Literature check:** D's St sits about 1.4% below Williamson's parallel-shedding fit (≈0.1408 at Re = 65).
- **Group A drag:** D's Cd = 1.395 is just below 03's bracket [1.40, 1.55]. 03's constants increase with D, so it should pass, but a re-run at the certified D is needed anyway.

## ff2seed on run D (2026-09-27)
- **Fit:** Ω = 0.436271 (St 0.13887), Cd = 1.39546, relative fit residual 3.2e-3 (want < 1e-3; D was still slightly aperiodic).
- **Harmonic max-amplitudes, k = 0..8:** 1.0e2, 3.9e-1, 1.1e-1, 5.8e-2, 2.0e-2, 1.1e-2, 5.1e-3, 2.8e-3, 1.1e-3. They fall by about 0.5 per harmonic, but k ≥ 5 may be the fit's noise floor. The converged orbit's decay decides K; K = 8 is likely too small for a 1e-12 residual.
- **Seed residual in the proof model:** |R| = 116, with G_int 61 and F_int 120.
  - G rows are r²-scaled, and spectral second derivatives of interpolated C⁰ P2 data amplify the mesh-scale kinks, so a large seed residual is expected.
  - A convention error is NOT excluded until Newton converges.
  - Node ordering was checked: mknodes ravels S.r × S.theta (warped θ) in the same order as pack.
- **Ω and D fall outside certified ranges:** Ω = 0.436 < 0.45 is below the range used by μ̄_k, P1 and P6; Cd = 1.395 is below 03's bracket. Re-certify both.
