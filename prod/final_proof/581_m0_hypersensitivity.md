# 581 — The m=0 closure is hypersensitive: the near-body m=0 field needs Γ(R) to ~1e-3, and the strip's Kelvin circulation is only good to 1–3%

## Kelvin target from the strip (ktest.py; strip driven by the exact disc states, DOV=2, x1=400)
Γ_K = −circ(strip) tracks the exact Γ(R,t) to 0.002–0.02 absolute (Γ ~ 0.2–0.87):

| t | 1 | 4 | 8.2 |
|---|---|---|---|
| Γ_K | 0.465 | −0.297 | −0.707 |
| exact Γ(R) | 0.463 | −0.292 | −0.716 |

Explicit bookkeeping (exact Γ(R,0) minus Δcirc minus outflow at x1) is no better.

## Closing ψ₀(R) (vertex Dirichlet, the accurate m=0 form of 580) from Kelvin
- The secant control a(t) ← a + κ(Γ_K − Γ_disc) diverges. ψ₀(R) has no instantaneous effect on ψ_r(R): the vertex lifting has zero slope at R.
- The identity form (PSI0K=2) is a(t) = ψ₀(r_in) − ∫_{r_in}^R u_θ dr with u_θ(r) = (Γ_K − 2π∫_r^R ω₀ r′dr′)/(2πr).
  - The identity itself checks to ~1% on exact states (idchk.py).
  - With r_in = R−3 it barely moves. With r_in ≈ 1.1 and relaxation 0.5 it converges, leaving only the fixed t=0 residual of 5.2e-3.
  - **Result: Γ_disc(R) matches the exact value to 2–3%** (0.478 vs 0.463 at t=1, −0.718 vs −0.716 at T/2). **But ψ₀(R) is completely wrong** (−0.011 vs +0.0098 at t=1), and the defect on r<10 is 8.3%.

## Mechanism
ψ₀(R) = −Γ(R) ln R/(2π) + ∫₁^R (1/r)∫_r^R r′ω₀ dr′ dr, with ln 48/(2π) = 0.616.

A Γ error of 0.015 (2%) shifts ψ₀(R) by 0.009, which is as large as ψ₀ itself. Near the body, the m=0 swirl responds to δΓ as δΓ/(2πr): δΓ = 0.015 gives δu ≈ 2.4e-3 at r ~ 1, about 8% of the phase mode's near-body velocity.

**So a 0.5% near-body defect needs Γ(R,t) to ~1e-3 relative.** Strip circulation numerics cannot give that: the advection is non-conservative, the lateral and outflow boundaries leak, and the exterior is truncated. Nor can the free-slope weak form: the vertex row is a near-singular, flux-like mode. Nudging its boundary forcing by 10% of the analytic Mass term gives 9–13% errors, and the derived term itself gives O(1). Adding the OSE mass/A column of the lifted slope dof also made it worse (0.025 → 0.036).

## Next
Γ must come from a conservative balance. Track the circulation inside r = R−2, where the disc vorticity is accurate:

  dΓ(R−2)/dt = −∮(u_r ω)_{total linear} R dθ + ν∮ω_r R dθ at r = R−2,

computed from the disc state. Then close the annulus R−2 < r < R with the strip's (accurate) annulus vorticity. Γ_ext is not used at all; the exterior enters only through the m≥1 row A, which is well-conditioned.
