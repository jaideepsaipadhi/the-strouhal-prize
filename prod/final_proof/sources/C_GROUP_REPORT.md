# Group C integration and referee report (Sept 25)

## Integration check: FAILS
- spec_newton.py does not use spec_ops, spec_residual or spec_tail. It imports spec_core only.
- There are four different delta(xi) definitions:
  - spec_core: exp(-xi/2), exact exponential
  - C1a: Metric.dcoef, a deg-10 polynomial of 0.25 exp(-xi/2)
  - C1b: delta_poly, a deg-4 polynomial of 0.25 exp(-xi/2)
  - C3: a deg-4 polynomial of 0.25 exp(-0.3 xi), with min 0.0628
- C3 requires Nphi=128, but the C2 command uses Np=81.
- The file names do not match: C2 writes spec_newton_Re50.npy, and C1a reads spec_orbit_Re50.npy.
- C1c: the tail block does not close. M* is about 234, k0 must be at least 59 (not 35), the Chebyshev tail is open, and the outer boundary terms are unbounded.

## Item verdicts
- C1a: interior residual bound certified (with a doc patch). Outer DtN, drag and phase rows are float-only.
- C1b: operators certified. The Laplacian round-off floor is 5e-10. Products must be dealiased in tau.
- C1c: certified as analysis. The tail is NOT closed.
- C2: code certified (smoke test passes). The pipeline has never run end to end.
- C3: certified with patches. Under the model, the phi strip is 1.2e-5 at the current parameters, so it fails. At delta_min=0.063 and Nphi=128 it is about 3.3e-7 (margin about 0.5 decade). The Theta^3 factor could use up that margin.

## MORNING_RUNS verdicts
All entries are REJECTED: C1a spec_residual, the C3 addendum and C2 spec_newton. No command is approved.

## Required before any approval
1. Fix one delta polynomial: C3's deg-4 polynomial of exp(-0.3 xi). Put it in spec_core, spec_ops and Metric.dcoef, and make spec_newton use it.
2. Set Np=129 (odd, as spec_core requires) or 128 per C3.
3. Unify the output filename between C2 and C1a.
4. Change the C3 PASS rule to cell_sup_bound.
5. Improve the GMRES preconditioner until a tiny test reaches rel<1e-6.
6. Resolve the C1c tail items.
