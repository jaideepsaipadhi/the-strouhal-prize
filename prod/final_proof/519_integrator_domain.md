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
