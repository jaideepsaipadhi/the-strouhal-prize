# 830 — The full-domain DF evaluator already exists (gal_jac), and it's cheap; but it lives in space-time coordinates

What 829 asked for is a single-domain derivative with no disc/strip split, so no Kelvin edge. That is the space-time Fourier–Galerkin system the orbit was computed with (scripts/gal: gal_core.residual, gal_jac.jac_action; r ≤ 48, DtN row-B at R = 48, SIZE 6,10,176,10,G8:2:24:3,Z8.0:96).
- n = 573,643 real unknowns (the orbit's harmonics plus Ω).
- ‖R(x̄)‖ = 1.887e-6, 1.9 s per evaluation.
- **Exact Jacobian action J·v in 2.5 s.** The Floquet A costs about 30 min per application.

gal_newton converged with right-preconditioned GMRES (Oseen PC, 38 inner its at the last step).

Measured with the cheap preconditioner (GAL_PC_BM=0, 0.7 GB): the power iteration on I − P·J in the raw coefficient norm settles at a gain of about **100–150**. So the bare PC is not a contraction. The bm=1 PC needs 7.6 GB, which doesn't fit in the 8 GB box. A contracting approximate inverse in space-time form needs GMRES or deflated Krylov wrapped around P. The raw coefficient norm is also not the D-norm, since ‖J v‖/‖v‖ ≈ 5.8e8 unscaled, so these gains are only indicative.

Two ways forward, and they are genuinely different:
1. **Mixed (keep A).** Use gal_jac only as the DF evaluator in Z₁ = ‖(−Aδ)^k + 𝒜_k ε‖. This needs maps between A's Floquet state space (t = 0 disc+strip state) and space-time harmonics: S (initial state → periodic trajectory) and its adjoint. Those are linearised period integrations, which brings back the closure the evaluator was meant to avoid. Weak.
2. **Space-time NK throughout.** Take x = the orbit harmonics, F = gal residual, DF = gal_jac (exact for the discrete system), and 𝒜 = a fixed linear Krylov/deflated inverse built around the Oseen PC. Every quantity (Y, Z₁, Z₂) then costs seconds per matvec instead of 30 min. Z₂ is the constant bilinear form, since NS is quadratic and the residual is quadratic in the harmonics. Cost: redo the norm (the weighted D-norm on harmonics), and the Galerkin-tail / DtN-exterior rigour that the Floquet route was carrying (docs 4xx–5xx).

Route 2 is about 1000× cheaper per operator application and has no Kelvin closure at all. It is the better place to close the budget, if its tail and exterior rigour can be taken from the existing 4xx–5xx work.
