# 519 — Correction: the outflow-layer "obstruction" (518) is an artefact of my integrator's domain, not of the certificate

## What the certificate actually integrates
457 §A1 replaced Schwarz (H4) with an exact global split, and 478 confirms it:
- Π is the spectral projector of the **Dirichlet** Stokes-type operator on D = {1 < r < b}, with its modes extended by zero.
- **The dynamics are global.** The disturbance v lives on the whole exterior, and only the *projector* uses Dirichlet modes.
- The Π → Q coupling is a traction pairing at r = b, and the far field is glued through the wide annulus A2.

So the integrator's columns are **global** trajectories Φ(t, s)e_j, started from Dirichlet modes e_j supported in D. **There is no Dirichlet wall at r = b in the dynamics.**
Integrating with ψ = ψ_r = 0 at RO = 14 (integ5) solves a different problem, and the wake-exit layer of 518 belongs to that wrong problem. 518's suggested fixes (a)/(b), which change Z1's
lemma, are therefore **unnecessary**. 518's last section is superseded.

**What survives from 518–518c.**
- The element-basis Galerkin stepper.
- The C port: it matches Python to 2.9e-12, at 0.6 s per step.
- The interior defect level, about 5e-6 V′-relative.
- The diagnosis that off-node and strong-residual measures are what matter.

## Correct domain for the stepper
The disturbance must be carried out to where the certificate's mid and far machinery takes over. The natural choice is **exactly gal's orbit setting**: r ∈ [1, R = 60] in gal's
radial basis, with **gal's closure/DtN rows at r = R**, i.e. the exact annulus DtN in the W variable (ppl-010-dtn) for the linearised far field.
- The linearised operator is then the time-domain form of the gal Jacobian, the same operator whose harmonic blocks gal already assembles (gal_jac). There is nothing new to derive.
- gal's mesh resolves the wake out to r = 60. That is the reason the orbit's in-band residual is small there (509), so no artificial outflow layer appears.
- **Cost.** gal at R = 60 has about 60 elements × 11 ≈ 280 radial dofs per m, against 126 now, and |m| ≤ 128. The C stepper's dense per-m solves scale as nb², about 5× more,
  so about 3 s per step and about 20 min per period. That is affordable for validation runs. For the 9.4e3 period-runs it needs banded (block-tridiagonal) per-m solves instead of dense
  inverses: C² elements couple only neighbours, so the cost becomes about nb·bandwidth, which brings it back to about 0.5 s per step.

## Next
1. Export from gal_core/gal_bc: the radial basis on [1, 60], the closure rows at R, and the DtN symbol, in the time-domain (per-k → per-t) form.
2. Swap integ5c's dense inverses for banded LU per m.
3. Re-measure the settled V′ defect on R60_4. Expect it near the interior level (1e-5), since there is no cut layer.

## Quick test: drop the artificial velocity-Dirichlet condition at RO (BCR = nat1)
Keep ψ = 0 at RO but free ψ_r. The IBP boundary term ν r ω φ_r then imposes ω = 0 naturally, which is a vorticity outflow condition. This adds 1 dof per m (127).
Settled run, R60_4, C stepper, 150 steps, h_min 0.01:

| | Dirichlet ψ = ψ_r = 0 (518) | natural (nat1) |
|---|---|---|
| last cell [13.99, 14] | 7.0e-2 | below the top 5 (< 4e-6) |
| \|d\| at the wake exit θ = 0, last 0.03 | 4.2e5 | **3.3e-3** |
| top cell | [13.99, 14]: 7.0e-2 | [8, 10]: 9.9e-5 |
| **total V′ defect / ‖ψ_t‖** | 2.8e-3 | **4.7e-6** |

**This confirms the correction.** The layer came from forcing *velocity* to zero on an outflow boundary. With a vorticity outflow condition the cut is harmless, and **the
stepper's defect is 4.7e-6 V′-relative over the whole domain.** That is the level the certificate needs, since Y₀ and b need only about 10% relative accuracy.

**What is still to bound.** The truncation of the *global* dynamics at RO is a modelling error, separate from the integrator defect. It is ψ = 0 versus the true far-field trace.
It enters through the domain of dependence. Upstream and lateral influence decays like e^{−U d/ν}, which is negligible. Downstream it is carried out, and the
certificate's Z2/Z3 machinery (456, 474) takes over beyond the mid zone. For the columns, put RO at the start of Z2's representation and glue there through A2's annulus.

## Truncation test: RO = 14 vs RO = 20, one full period (410 steps), data supported in r < 7, ψ(T) compared on r < 7

| outer condition | ‖ψ₁₄ − ψ₂₀‖ / ‖ψ₂₀‖ on r < 7 |
|---|---|
| nat1 (ψ = 0, ω = 0 natural) | **0.18** |
| 'lap' (ψ_r = −mψ/r plus exterior potential energy in Mass) | 1.02, with norm growth; **treat as a bug or inconsistent boundary terms; do not use** |

**Reading.** The near field after one period depends on the outer radius at the 20% level. The mechanism is physical, not numerical. In one period the disturbance is advected
about 16 units downstream, past RO = 14. In the RO = 14 run that vorticity has left the domain. In the RO = 20 run it is still present at 14–20, and through Biot–Savart its induced velocity
reaches r < 7 at order Γ/(2πd) ~ 10%. So **the columns cannot be computed on a near-only domain**. The integrator must carry the disturbance vorticity out to the mid zone's extent,
X ≈ 100 downstream (456/474: Z2 weighted vorticity, x ≤ X), with the far→near coupling by multipoles/BS. That is exactly 488's design, which uses near elements plus the mid zone on
Gauss nodes with analytic BS. The near-only stepper of 518–519 is the near block of that, validated to 4.7e-6, and it is not usable alone.

**'lap' needs a proper derivation.** With φ(RO) ≠ 0, the IBP of the viscous and advective terms leaves boundary terms that the code does not include. The proper outer coupling is the
mid zone itself, not a local condition.

## Next
Build the mid-zone block, the 467 kernels: weighted vorticity on x ∈ [7, 100] in a strip, advected by U, with velocity from analytic BS of the whole vorticity. Couple it to the near
block through A2's annulus. The cost driver is the mid-zone size, about 1.5e3 unknowns per 488. In C that is small next to the near block.

## Outer-radius convergence of the near field (nat1, one period, data in r < 7, compared on r < 7)
Velocity norm (|ψ_r|² + m²|ψ|²/r²), which is gauge-free. Raw ψ overstates the m = 0 difference by its additive constant.

| RO | vs RO = 60 |
|---|---|
| 14 | 9.1e-2 |
| 20 | 6.3e-2 |
| 36 | 2.8e-2 |

These were the gal-mesh runs at RO = 36/60: 144/200 dofs per m, 10–17 min per period in C.
- **Convergence is algebraic, about c/RO with c ≈ 2.5,** which extrapolates to about 4% still at RO = 60. This is the Biot–Savart far field of the vorticity that left: an algebraic tail,
  not a truncation-resolution issue.
- **Split by m (ψ metric):** m = 0 carries 80% of the RO = 14 difference and 52% of the RO = 36 one, and m = 1 carries 34% at RO = 36. So it is the **monopole and dipole** of the exited
  vorticity, i.e. net circulation and impulse carried downstream.
- **Consequence.** No finite polar domain gets the columns to 1% by size alone. The fix is the far→near multipole coupling already in 474, made explicit in the integrator:
  - accumulate the circulation and dipole fluxes of ω leaving through r = RO;
  - add their exterior potential, ψ_0 ∝ Γ log r and ψ_1 ∝ (p·e_θ)/r, as boundary data at RO.

  That is a 2–4 dof-per-time-step exact correction, local in time, so it is cheap. It should take care of most of the c/RO tail, and the remaining m ≥ 2 part decays like RO^{−m}.

## Outer condition by mode (one period, velocity norm on r < 7)
- **m0free:** m = 0 fully natural at RO; m ≥ 1 have ψ(RO) = 0.
- **allfree:** every m fully natural at RO.

| comparison | total | m = 0 | m ≥ 1 |
|---|---|---|---|
| nat1: 14 vs 36 | 9.5e-2 | 5.6e-2 | 7.7e-2 |
| **m0free: 14 vs 36** | 6.3e-2 | **7.3e-3** | 6.3e-2 |
| allfree: 14 vs 36 | 0.79 (ill-posed at small RO: natural conditions on the inflow arc) | | |
| allfree vs m0free at RO 36 | 8.6e-3 | | |

**Reading.**
- **m = 0 is solved.** ψ₀(RO) = 0 imposed an artificial circulation constraint. Together with no-slip, ψ₀(1) = ψ₀′(1) = 0, it over-determines the m = 0 Poisson problem.
  Freeing ψ₀ at RO is exact, since the m = 0 velocity u_θ = Γ(r)/2πr depends only on interior vorticity. That cuts the m = 0 discrepancy 8×. **Use m0free from now on.**
- **m ≥ 1 is what remains,** about 6% at RO = 14. It is the interior harmonic field Σ (r/s)^m of the vorticity *outside* RO, which no local condition can supply. Natural conditions on every m are
  ill-posed on the upstream arc. So the remaining tail needs **explicit tracking of the exited vorticity**: the mid-zone block, or at least its m = 1 dipole flux, as the next
  correction. That is the build listed in the Next section above.

## m0free convergence in RO (one period, data in r < 7, velocity norm on r < 7, reference RO = 60 m0free)

| RO | total | m = 0 | m = 1 | m ≥ 2 |
|---|---|---|---|---|
| 14 | 6.6e-2 | 7.0e-3 | 4.8e-2 | 4.4e-2 |
| **36** | **2.8e-3** | 3.5e-4 | 1.6e-3 | 2.3e-3 |

**Reading.**
- **Once the artificial m = 0 constraint is gone, the tail is no longer algebraic.** The nat1 runs had RO 36 vs 60 at 2.8e-2. With m0free it is 2.8e-3, 10× better and
  23× better than RO = 14. The earlier c/RO behaviour was almost entirely the m = 0 circulation over-determination feeding the other modes through advection.
- **What is left for m ≥ 1 falls fast,** like the interior (r/s)^m factor of the exited vorticity. With r < 7 and s ≥ 36 that is ≤ 0.2 for m = 1 and squares for m = 2, and it is weighted
  by how little vorticity has reached s in one period.
- **Consequence.** For one-period columns, **a polar near domain to RO = 36 (gal's mesh, m0free outer condition) gives the near-field response to about 0.3%**, against a requirement of
  about 10%. **The mid-zone block is not needed for the near block's columns at the one-period level.** It is still needed for multi-period runs (the Neumann tail,
  k ≤ 13 periods), where the vorticity reaches s ≫ 36 and the far zone matters. And it is needed for Theorem A's causal slave.
- **Cost:** RO = 36 has 145 dofs per m, about 10 min per period in C with the dense per-m solves.

## Banded C stepper (integ6c.c)
- **Export (integ5.py EXPORT2).** The dofs are permuted by support position, which gives a symmetric band width kb = 15 at RO = 36. The file holds dense Mass and A per m plus the constraint index.
  m0free means no constraint at m = 0 and ψ(RO) = 0 imposed by row/column replacement for m ≥ 1, which keeps the matrices SPD and banded.
- **Solves.** C builds band storage and Cholesky-factors Mass and Mass + dνA (6 d-values) per m. The Mass⁻¹, implicit and −νA applications are banded solves and matvecs.
- **Check.** It agrees with the dense stepper (integ5c) to **2.8e-12** over 5 steps at RO = 36.
- **Speed.** 1.5× on the solve side: 5.9 vs 9.0 CPU-s for 5 steps. The remaining cost is the quadrature-point basis products and the FFTs, which are now the bottleneck.
  A period at RO = 36 is about 4 min wall-clock on 2 cores.

## Next: the first Y₀
Y₀ = ‖A F(x̄)‖ in the monodromy route (456 §1, bordered):
1. **Forcing.** Add a forcing term f(t) = −P F(x̄)(t) to the stepper, using the orbit residual's time harmonics at the quadrature points (yest's r_ω, restricted to r ≤ RO).
2. **Forced period.** Compute g = ∫₀ᵀ Φ(T, s) f(s) ds as one forced period from v = 0.
3. **Floquet solve.** Solve (I − M)v₀ = g, bordered with the phase condition, by GMRES. Each M-application is one unforced period, so about 4 min.
4. **Distance.** Y₀ ≈ sup_t ‖v(t)‖_{H¹}.

**Caveat.** The tail part of F (|m| > 128) needs MM = 256 in the stepper. That doubles NM, and NTG goes to 1024.
