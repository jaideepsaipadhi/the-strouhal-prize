# 811 — The m = 0 interface condition is badly violated along the amplified directions

Instrumented the inline step (floqc MISM=1): at every step, u_θ from the disc at its outermost quadrature radius
(−B₁·ψ₀) versus the 1-D swirl solution at the same radius, on the v₁ tangent (unit D-norm, records zero,
IMPL=1 PC=3; mism.py):
  rms |u_disc − u_1D| = 3.2e-2,  rms |u_1D| = 8.8e-2,  rms |u_disc| = 5.8e-2  ⇒ **36 % relative mismatch**.

Both pieces model the same physical azimuthal velocity at the same radius; in the continuum they are equal.
The inline closure only matches ψ₀ through the projection Pf·(u·W) (a weighted fit of the 1-D profile into the
disc pivot), not u_θ; the lagged closure sets the pivot from period records. Neither enforces velocity continuity,
and on the large-scale, m = 0-heavy amplified inputs the violation is O(1). This is the concrete form of the
Z₁ model defect (807–810): different ways of *not* enforcing the same matching condition disagree by ~0.5 % of the
map output after one period, and the true (matched) operator differs from both by an unknown amount.

Enforcing the matching directly (EDGEV: pivot chosen so u_disc = u_1D at the outer quadrature radius), even inside
the implicit per-step loop, blows up (NaN within the period): the pivot influences u_θ there only weakly
(small B₁[pivot]), so the pointwise condition is ill-conditioned — consistent with 771's explicit failure.

So the interface needs a well-posed matching formulation: ψ₀ and u_θ continuity imposed in a weak (Galerkin /
least-squares over a matching band, or DtN-type) sense with both as unknowns, rather than a single pivot fit.
That is the real content of route 2. Until the interface is matched, Z₁ cannot be made small, because the
amplified directions are exactly the ones that load the m = 0 interface.
