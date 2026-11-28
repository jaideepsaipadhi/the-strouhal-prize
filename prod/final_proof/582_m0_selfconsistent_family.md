# 582 — The m=0 edge value cannot be closed from inside: interior/annulus identities have a family of self-consistent fixed points. Only Kelvin (the exterior circulation) selects the right one, to ~1e-3.

## Check of the conservative split on exact states (ktest.py, end of window)
Γ_disc(r_c = 45.96) = −0.1226, and the strip annulus 46<r<48 holds −0.5900, a sum of **−0.7126 against the exact Γ(R) = −0.7163 (0.5%)**. The annulus carries most of the circulation: the wake is crossing it. The disc's own annulus vorticity (exact state) gives −0.5750.

## Coupled, ψ₀(R) from the inner identity (GCONS + SANN: Γ(R) = Γ_disc(r_c) + strip annulus, annulus ω₀ from the strip, PDEL=2, relaxation 0.5)
The iteration converges quickly (|dA0| 2.5e-3, then 1.2e-4, then a fixed t=0 residual). **But it converges to the wrong ψ₀(R).**

| t | 1 | 4.1 | 8.2 |
|---|---|---|---|
| model ψ₀(R) | 0.0080 | 0.0085 | 0.0093 |
| exact ψ₀(R) | 0.0098 | 0.0066 | −0.0080 |

Defect on r<10 is 6.9%.

## Reading
Γ_disc(r_c) and the disc's near-R swirl depend on the imposed ψ₀(R). Any identity built from disc data plus annulus data is satisfied by a whole family of (ψ₀(R), state) pairs, so the fixed point is self-consistent and wrong.

The selecting information is the m=0 physics at R: the circulation flux, i.e. Kelvin with the exterior circulation. By 581's sensitivity (ψ₀ ≈ −0.62 Γ + …), that circulation is needed to ~1e-3. The strip gives 0.3–3%, because its advection is non-conservative and it loses circulation through the lateral boundaries y=±12 (frozen ζ, nonzero V) and the outflow.

## What would work
1. **A conservative (finite-volume) strip with exact flux bookkeeping**: total circulation conserved to round-off, including the lateral and outflow fluxes. Then Γ(R) = Γ_tot(0) − Γ_strip(t) − Γ_lost(t) to ~1e-4. This is the clean route, and its cost equals the current strip.
2. Or fix the m=0 slope-pivot weak form (581/580: 2.5% even with exact data; the vertex row is near-singular). No mechanism found.

Everything else in the coupled model is now in place: m≥1 row A well-conditioned, DOV=2 overlap, p=10 basis, frac-weight ψ_ind, x1=400. With exact m=0 data the model gives 0.57%.
