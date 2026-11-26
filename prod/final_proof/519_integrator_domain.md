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
