# 577 — Strong (pointwise) check: the continuous linear operator is consistent with the orbit. So the 2.7% exact-nesting floor (576) is discrete or weak-form.

lcheck.py checks pointwise at t=0, on the quadrature radii × θ grid (MM=176, NTG=768), that

  ∂_t ω̇ = ν Δω̇ − Ū·∇ω̇ − u̇·∇Ω̄,

with ω̇ and u̇ the phase-mode fields from the orbit coefficients, ∂_t² from k²Ω², and Ū, ∇Ω̄ from integ5's background.

| r | 1–1.1 | 1.1–1.5 | 1.5–3 | 3–10 | 10–30 | 30–48 |
|---|---|---|---|---|---|---|
| ‖residual‖/‖∂_t ω̇‖ | 5.4e-3 | 1.7e-3 | 2.9e-4 | 2.6e-5 | 9.2e-4 | 1.7e-3 |

So the background assembly, KO and the derivative formulas are consistent with the orbit to ≤5e-3. The 2.7% floor is not a wrong operator. It comes from the time-stepped weak form with inhomogeneous boundary data.

Tried: the Mass boundary term −Rψ_tr φ with inhomogeneous row A, i.e. an extra −Q̇ v0 with Q = m v0p q. Scanned with a QSGN factor on that term:

| QSGN | 0 | 0.5 | 1 | −0.5 | −1 |
|---|---|---|---|---|---|
| r<10 defect | 0.027 | 0.030 | 0.088 | 0.085 | 0.142 |

The analytic value (−1) is the worst, so the lifting in ab_sub (M e_p q̇ includes m v0p²) probably already carries it. QSGN is left at 0 (off).

Open, for the floor:
- the affine lift's consistency inside the SDC sweeps (q̇ is piecewise constant per step, but the floor is H-independent);
- the m=0 GBC Dirichlet on ψ_0(R) versus gal's free flux dof;
- the symmetrisation of A done in the CVEC path (566) versus the exact weak form.
