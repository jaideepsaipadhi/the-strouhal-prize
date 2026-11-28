# 584 — Conservative strip: circulation budget closes to 2e-5. Kelvin Γ(R) from it is ~1e-3 early, ~1% at T/2.

## The old strip is not conservative (cons.py)
On the pure strip (no disc), Σζ + boundary outflux − Σζ(0) drifts by −1.5e-3 (t=2) and −5.8e-3 (t=8).

## Flux-form strip (strip.py, `cons=True`, rhs_cons)
- Face fluxes F = (U ζ + u Ω̄_W) − ν∇ζ, second order, telescoping.
- RK4 accumulates the outflux in step (s.steplost).
- Losses are counted only through faces adjacent to strip-owned cells (s.ownmask = r > R_c). The inflow and lateral faces inside the disc-owned region are internal, not losses.

The budget residual is 2.5e-6, 7.4e-6, 1.4e-5 and 2.3e-5 at t = 2, 4, 6, 8 (cons2.py).

## Kelvin from the conservative strip (ktest3.py, exact disc states, DECOMP, DOV=2)
Γ(R) = Γ_tot − Γ_owned(t) − lost(t) + Γ_annulus(t), with Γ_tot = Γ(R_c,0) + Γ_owned(0), using binary cell masks consistent with the telescoping.

| t | 1 | 2 | 4 | 6 | 8.2 |
|---|---|---|---|---|---|
| exact Γ(R) | 0.4628 | 0.1987 | −0.2915 | −0.7853 | −0.7163 |
| cons, h=0.25, x1=400 | 0.4637 | — | −0.2887 | −0.7808 | −0.7231 |
| cons, h=0.125, x1=200 | 0.4631 | 0.2008 | −0.2895 | −0.7881 | −0.7364 |
| (583) non-cons, h=0.25, x1=400 | 0.4627 | — | −0.2959 | — | −0.7305 |

Up to t≈5 the h=0.125 run is at the 1e-3–3e-3 level. The late error grows with the outflow through x1=200 (lost reaches 0.11): the upwind outflow row feeds the face flux. With x1=400 the late error is 0.007.

## Assessment
Conservation is no longer the limiting error. What remains is strip truncation (second-order FV, outflow treatment) and possibly W fidelity at the ~1% level.

The m=0 closure needs Γ(R) to ~1e-3 over a period. That is reachable early but not yet late. The next levers:
- a longer strip (x1 ≥ 400) at h=0.125;
- a characteristic outflow condition;
- a check of W against the gal orbit beyond the overlap.

Then run the coupled map with KELVIN = conservative Γ(R) as u_θ(R) data. That also needs a fixed m=0 slope-pivot weak form (580/581), or ψ₀(R) via the 581 identity with Γ(R) given (not self-consistent this time, since Γ comes from outside).
