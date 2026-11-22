# 488 — Validated linear integrator: specification (the last certificate-side build)

## What it must produce

The slow set has ≈ 360 functionals:
- 209 Dirichlet Ritz vectors on r < 15;
- 10 wall-pressure g_m;
- 30 J_int representers;
- 21 mid-field vectors;
- the near-part potential modes.

For each slow vector e_i, and on the multi-shoot grid t_j = jτ with τ ≈ 0.01 and S ≈ 1600 steps per period, the integrator must produce:

1. **Forward columns.** Enclosures of P_{j+1} Φ(t_{j+1}, t_j) e_i and of ‖Q_{j+1} Φ(t_{j+1}, t_j) e_i‖_X.
2. **Adjoint rows.** The same for Φ*.
3. **Neumann iterates.** R^k g for g ∈ ran F and k ≤ 13 periods. These are the same forward runs, continued.
4. **Defect certificates.** For each run, a computed ṽ(t) and a rigorous bound on ∫‖ṽ_t − L(t)ṽ‖_{X*} dt. That is turned into an error bound through the per-step contraction (469/478): |e(T)| ≤ Σ_j ρ^{S−j} δ_j.

## Representation

| zone | representation | where it already exists |
|---|---|---|
| Z1′ (r < 15, Dirichlet velocity) | gal radial elements × Fourier θ; stream function | gal basis, and the cert_near buckling basis for P |
| annulus/mid (x ≥ 7 strip) | weighted vorticity on Gauss nodes, with analytic BS of the basis (467) | midharm (FFT version, to be replaced) |
| Z3 | group-A periodic slave, no time stepping | Theorem A |

The coefficients come from the frozen orbit: L(t) = Σ_{|k| ≤ 10} L_k e^{ikΩt}, built once from the orbit harmonics. The same coefficients enter the 465/485 envelopes.

## Time stepping

- **Scheme:** a Chebyshev or collocation polynomial in t on each step (degree q ≈ 8). Exponential-integrator splitting of the stiff νA part. The result is a polynomial trajectory ṽ(t) whose defect can be evaluated exactly in the representation.
- **Defect:** r(t) = ṽ_t − L(t)ṽ. This is a polynomial in t times known spatial fields.
  - Its X* norm comes from the coefficient sums plus the envelope machinery (465), which is the same one-sided Ehlich–Zeller in t.
  - The spatial truncation part of the defect, i.e. the part of L ṽ outside the representation, is bounded by the tail coercivity of 464, with the same constants.

## Cost model

There are about 2·360·13 ≈ 9.4·10³ period-runs, each with about 1600 steps. With a spatial dimension of about 3·10⁴ (near) plus 1.5·10³ (mid) and a dense-in-θ banded operator, one step costs about 10⁷–10⁸ flops. That is about 1–10 s per period-run on one core, so **≈ 3–30 core-hours** in total. It is embarrassingly parallel. The defect bounds roughly double this.

## Build order

1. The near-zone operator in time-domain form, L(t) from the orbit harmonics, with a float time-stepper. Validate it against the existing Floquet multipliers (floq.py) and the gal Jacobian.
2. The polynomial-in-time trajectory and an exact defect evaluator.
3. Rigorous defect norms (465 machinery).
4. The mid-zone kernels (467) and the coupling functionals (481, 483, 484).
5. Adjoint, multi-period, the cyclic Woodbury assembly, and the final inverse bound.

Each stage is independently testable. Stages 1 and 2 are where the real code is. Stages 3–5 reuse what already exists.
