# 812 — Root of Z₁: the Kelvin edge datum, and a first attempt at an exact circulation-flux closure

811's 36 % u_θ mismatch, re-measured with slaved records (mism2.py), grows sweep by sweep (36 % → 47 % → 69 % → 89 %):
the disc's m = 0 block and the 1-D swirl model are two *separate* m = 0 dynamics coupled only through one pivot
number. That is exactly what 776 already fixed with M0BLK (the 1-D swirl model *is* the disc's m = 0 block;
verified exact to 2e-4 given exact edge data). With one m = 0 dynamics, 776 found the single remaining defect:
the Kelvin edge datum u_θ(R) = Γ(R)/(2πR), taken from the strip's circulation inventory, carries a ≈ 2.2 % error
(correlation 0.9998, amplitude/phase), while m = 0 is hypersensitive to it (581: needs ~1e-3). 808–811 have now
traced Z₁ to the same place: the amplified inputs are m = 0-heavy, so this 2 % datum error is what A multiplies.

Attempt (floqc SELFK=1, VK switch): evolve u_θ(R) by the exact circulation flux through r = R,
d u_R/dt = ν·(L u)(R) − F(R), with F the same Reynolds-stress forcing the 1-D model uses, CN in time.
- VK = 1 (viscous term by one-sided differences on the 1-D grid, explicit): unstable (u_K → 3.5e2 in one period;
  ν/h² · H ≈ 4).
- VK = 0 (advective flux only): stable but wrong, 959 % error, correlation −0.25 — the viscous flux at R is not
  negligible at Re = 50.
So the flux closure needs the viscous circulation flux 2πRν ∂_r ω₀(R) taken implicitly (inside the 1-D solve, as a
Robin-type row replacing the Dirichlet row at R) or from the disc's smooth spectral representation of ω₀ near R.

State of the proof budget: Y (α_r ≈ 0.03) and Z₂ (α₂ ≈ 10–12, threshold-level) are estimated; Z₁ is blocked
by this one datum, which must reach ~1e-3·(1/σ-alignment) accuracy along the amplified directions.

## 812b — implicit version also fails
SELFK=2: u(R) evolved by the 1-D PDE row itself at r = R (one-sided second-order stencil, backward Euler, inside the
1-D solve's matrix) instead of a Dirichlet datum. Period 0: u_K mean 2.8e5 — blow-up again. With a single m = 0
dynamics (M0BLK) and no exterior anchor, the edge circulation has nothing restoring it; one-sided boundary closures
feed a growing m = 0 mode. The edge datum has to come from the exterior (strip) — i.e. the fix is accuracy of the
strip's Γ(R) (584's open item: conservative-strip circulation ~1e-3 early, ~1 % at T/2), not a local closure.
