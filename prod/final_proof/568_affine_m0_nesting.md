# 568 — Affine m=0 condition (integ9c GBC): implemented and verified. One-way nesting with exact u_θ(RO) makes things WORSE. Reason: the outside vorticity's induced field.

## Implementation (integ9c.c, env GBC)
The m=0 slope dof is prescribed as y_p(t) = a(t), with a taken from a table at t = nH (linear interpolation). The other pieces:
- explicit solve: rows j≠p get −M_jp ȧ, and x_p = ȧ;
- implicit solve: rows get −(M+dνA)_jp a(t_node), and x_p = a(t_node);
- initial y_p = a_0.

Checks:
- GBC ≡ 0 reproduces the CVEC dtn run exactly (difference 0.0).
- The response is exactly linear in a (±a give the same norm, a/2 gives half).
- The constraint is met: y_p(T/2) equals the target to 1e-16.
- The slope dof is local, supported on [18,20] at RO=20.

## Nesting test
a(t) is taken from the RO48 run's ψ_r(RO_s, t) for m=0 (gbc.py). Γ(RO_s, T/2) in the big run is −0.102 / −0.0226 / −0.0044 at RO_s = 16 / 20 / 24.

| RO | homogeneous (566) | prescribed exact u_θ(RO) |
|---|---|---|
| 16 | 9.5e-3 | 9.9e-2 |
| 20 | 1.9e-3 | 2.3e-2 |
| 24 | 3.7e-4 | 6.0e-3 |

The prescribed run's error is an m=0 swirl with circulation ≈0.17 that is nearly constant over 1.5<r<18. It is balanced by a sheet of opposite sign in the last element.

## Why
Prescribing only the azimuthal mean of u_θ on r=RO is not a valid closure on its own. The true field at RO is the disc field plus the field induced by the outside vorticity. On the circle, the outside vorticity's induced velocity has zero mean u_θ, because none of that vorticity lies inside the circle, but it is strongly θ-dependent. With the m≥1 modes held to the irrotational DtN, imposing the m=0 circulation creates a mismatch on the upstream (inflow) arc. There the boundary sheet is advected into the domain toward the body, reaching it within T/2.

So the circulation condition u_θ(RO) = −Γ_out/(2πRO) is correct only together with the Biot–Savart velocity of the outside vorticity as a source term, i.e. exactly the coupled disc+strip of 565, now with integ9c + CVEC + GBC.

## Status
- The homogeneous 566 closure stands: exponential in RO, RO=24 at 4e-4 over T/2.
- To go below RO≈24, the coupled run needs:
  1. the strip started at x0 ≈ RO;
  2. the base flow on RO<r<48 taken from the c48 background harmonics (stripbase currently uses W only for x ≥ 36);
  3. per sweep, both the GBC table from the strip circulation and the FSTEP feedback.
