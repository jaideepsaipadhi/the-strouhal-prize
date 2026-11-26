# 518 — Integrator in gal's element basis (integ5.py): built, consistent; the real defect source is the outflow layer at the Dirichlet cut

## Build
- **Unknowns and form.** Galerkin in the stream function on gal's own C² degree-10 elements, on [1, RO = 14]: 9 elements, 71 dofs per m, |m| ≤ 128.
  The weak form is Mass ψ_t = −νAψ − ⟨N, φ⟩, with ψ = ψ_r = 0 at both ends.
- **Background.** U and ∇Ω̄ exact per angular mode at the quadrature radii (gal + base + lift), on a 768-point θ grid, so the products are unaliased.
- **Time stepping.** IMEX SDC as in integ3 (Lobatto M = 5, LU trick). About 4 s per step at K = 10.
- **Checks.**
  - **Discrete consistency:** the weak residual of the trajectory is 1e-10, i.e. the solver solves its own equations.
  - **Mass identity:** ⟨−Δψ_t, φ⟩ = Mass·ψ_t to 1e-14.
  - **Basis ψ'''':** checked against finite differences of ψ'''.

## The strong (elementwise) defect, and what dominates it
- **Diagnostic 1: random coefficient data.** The elementwise strong residual is O(1) relative, and its weak projection is 0.3. The data is rough at element scale, so
  the residual lives in the inter-element jumps ν[ω_r]. Those are not in the elementwise strong residual; in the V′ bound (509e interpolant, e = e′ = 0 at the nodes) they vanish.
  This is a test-data artefact.
- **Diagnostic 2: smooth data** (R60_4 lift-free orbit; the same holds with the lifted Ls5), after 20 steps:

| r band | strong \|d\| | \|ω_t\| |
|---|---|---|
| 1–1.45 | 5.9e-3 | 2.3 |
| 3–8 | 1.8e-2 | 69 |
| **8–14** | **1.7** | 0.36 |

  The interior is fine, at about 3e-3 to 3e-4 relative early in the run. **Everything bad is next to r = RO.**

**Mechanism.** The cut r = RO is a Dirichlet *velocity* boundary, ψ = ψ_r = 0, and the flow leaves through it. A Dirichlet condition at an outflow boundary forces an advective
boundary layer of thickness ν/U ≈ 0.04, and the last element has width 2. It is resolved by neither the elements nor the earlier Chebyshev grid, which was clustered at the wall only.
**This also explains most of 517's NR-dependence.** The Chebyshev defect was dominated by the same outflow layer, not by the interior truncation.

## Consequence for the certificate design
Z1 is a Dirichlet annulus by construction (456/474), so the outflow layer belongs to the *model* and has to be resolved. The validated integrator then needs either:
- **(i) a mesh graded toward r = RO,** with elements down to about 0.01 over the last 0.2. That is cheap: about 6 more elements, which keeps the banded cost;
- **or (ii) a cut condition without an outflow layer.** For example, a Robin/Oseen-absorbing condition, or the overlapping Schwarz glue (H4), where Z1's outer data comes from the mid zone
  rather than from Dirichlet zero.

(ii) changes the certificate's Z1 lemma. (i) is mechanical, and the next step: rebuild integ5's mesh with grading at RO, then re-measure the strong defect.
