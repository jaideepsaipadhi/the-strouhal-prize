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

## Graded mesh at RO (GRADE=1: geometric cells from h_min at RO, doubling inward to r = 12; gal_basis.RadialBasis, p = 10)
R60_4, smooth data, 20 steps.

| mesh | strong \|d\|, r 8–13.8 | strong \|d\|, r 13.8–14 | C(p)h²-weighted (V′-type) defect / same norm of ω_t |
|---|---|---|---|
| gal mesh (9 el.) | 0.95 | 1.4 | 4.6e-2 |
| h_min 0.1 (13 el.) | 1.3 | 3e2 | — |
| h_min 0.04 (14 el.) | 6.3e-2 | 1.2e3 | 1.2e-2 |
| h_min 0.01 (16 el.) | **4.0e-4** | 9.8e3 | **6.1e-3** |

**Reading.**
- **The outflow-layer mechanism is confirmed.** With h_min = 0.01, which resolves ν/U, the r = 8–13.8 strong defect drops 2400×.
- **The huge L² values in the last cells are not a defect blow-up.** Inside the layer, νΔω and U·∂_rω are each about |ω|/δ ~ 1e2–1e3 and cancel, so the residual is
  dominated by roundoff in ψ'''' ~ (p²/h)⁴. The plain L²-relative metric is meaningless there.
- **In the certificate's own weight,** C(p)(h/2)²√(b/a) per cell (509e), the tiny cells are suppressed. The weighted ratio falls monotonically: 4.6e-2 → 1.2e-2 → 6.1e-3.
- **What is still open.**
  - **A consistent normalisation.** The denominator should be ‖ω_t‖ in the true V′ norm, not the h²-weighted one.
  - **A settled run.** 20 steps from smooth data still carries the start-up transient.

  Both need runs of about 10 minutes in Python at the graded mesh.

## Next
Port the integrator core to C (user preference, Nov 26): the banded per-m solves, the pseudo-spectral N with FFTW, and the SDC sweeps. The 16-element, p = 10, |m| ≤ 128 system is
about 126 × 129 complex unknowns, so a C version should run a period in well under a minute. That makes the settled, properly normalised V′ defect and the later 9.4e3
period-runs (488) affordable.

## C stepper (integ5c.c) and the settled V′ defect
- **Build.** integ5.py EXPORT dumps the static data: basis at the quadrature points, per-m Mass⁻¹, −νMass⁻¹A and (Mass + dνA)⁻¹Mass for the 6 SDC d-values, and the background
  harmonics, about 270 MB. integ5c.c does the IMEX-SDC stepping in C, with FFTW (prototypes declared directly, linked against libfftw3.so.3), OpenMP on 2 cores, and the
  background cached per Lobatto node time.
- **Check.** It agrees with the Python stepper to **2.9e-12**.
- **Speed.** About 0.6 s per step wall-clock at 16 elements × 126 dofs × 129 modes, so about 4 min per period, against 7.5 s per step in Python.
- **Settled run** (R60_4, smooth start, 150 steps = 6 time units, h_min 0.01). The defect is the C(p)(h/2)²√(b/a)-weighted strong residual. It is normalised by
  ‖ω_t‖_{V′} = ‖ψ_t‖_{L²}, using ⟨ω_t, φ⟩ = ⟨ψ_t, −Δφ⟩.

| | value |
|---|---|
| total V′ defect / ‖ψ_t‖ | **2.8e-3** |
| cell [13.99, 14.00] | 7.0e-2 (dominates) |
| cell [13.97, 13.99] | 3.7e-3 |
| cell [13.93, 13.97] | 2.0e-4 |
| interior cells, r ≤ 13.9 | ≤ 1e-4 each, so the interior ratio is **≈ 5e-6** |

  With h_min 0.02 the last cell gives 9.9e-2, and the ratio is 3.9e-3.
- **Reading.** Away from the cut the integrator is at the 1e-5 level, which is adequate. The residue sits in the last 0.03 next to r = RO. Halving h_min lowers the
  last-cell contribution only 1.4×, while its h² weight drops 4×. So the strong residual there *grows* as h shrinks. That is the signature of either roundoff in ψ'''' ~ (p²/h)⁴, or a non-smooth
  corner behaviour of the Dirichlet-outflow problem, for example where the normal velocity U·n changes sign at θ = ±π/2 and the layer thickness ν/|U·n| blows up.
  **Open:** tell these apart. Two tests:
  - evaluate the last cell's residual in long double, which isolates roundoff;
  - resolve the layer in θ by examining the defect's angular distribution.

  If it is the tangency points, the Dirichlet cut is structurally bad there, and option (ii) (a different cut condition or Schwarz glue) is needed after all.

## θ-distribution of the last-0.03 defect (THDIST, settled run, h_min 0.01)

| θ (deg) | 0 | 30 | 60 | 80 | 90 | 100 | 120 | 150 | 180 | 270 |
|---|---|---|---|---|---|---|---|---|---|---|
| \|d\| | **4.2e5** | 2.2e4 | 1.2e5 | 2.7e4 | 8.4e3 | 2.9e3 | 6.0e2 | 1.0e2 | 34 | 7.1e3 |

The argmax is at θ = 1.9°.

**Reading.** The defect is **not** at the tangency points ±90°. It peaks on the downstream centreline, where the outflow is strongest and the wake crosses the cut,
and it falls by four orders towards the upstream side. So it is the **outflow layer where the wake exits**. This layer is thinner and harder than ν/U suggests, because it is
coupled to the wake's narrow angular structure: width ~1 at r = 14, which is Δθ ≈ 0.07, near the m ≤ 128 limit, so the radial layer and the angular gradients interact.
Refining radially alone does not converge, which matches what we saw.

**Consequence.** A Dirichlet cut through the wake at r = 14 is structurally bad for a validated integrator. The defect concentrates at the exit point. 474's architecture has
Z1 = the annulus 1 < r < b with b ≈ 7–15, so the cut crosses the wake by construction. The fix belongs at the architecture level:
- **(a) A cut that the wake does not cross with a Dirichlet condition.** Use a non-reflecting or Oseen-outflow condition on the downstream arc, keeping Dirichlet only upstream.
- **(b) Let Z1's outer data come from the mid zone (Schwarz glue, H4)** instead of zero. Then the trace at r = b matches the wake and no layer forms.

Both change 456/474's Z1 lemma. (b) is the H4 item already listed as the only structural [O]. **This finding turns H4 from "structural" into "needed for the integrator to
converge at all near the cut".**
