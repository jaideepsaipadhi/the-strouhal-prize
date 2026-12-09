# 814 — Stokes closure for the edge swirl: exact identity, but it does not anchor the dynamics

u_θ(R) = Γ(R)/(2πR) with Γ(R) = 2π∫₁^R ω₀ r dr (no-slip ⇒ zero body circulation): an exact identity using only the
disc's prognostic vorticity.
- Static check on the exact orbit tangent ẏ (stokes.py): quadrature error 3.5e-3 (disc radial weights wr).
- KINST=2, applied after the step (edge in-step still from inventory): 4.3 %, 3.5 % (periods 1–2), corr 0.9994.
- KINST=2 applied consistently inside the per-step PC loop (PC=3): 85 %, corr 0.68 — the loop has no exterior
  anchor, same failure mode as 812's local closures.
So every closure of the m = 0 edge that uses only disc-side information is either inconsistent (mixed) or
un-anchored (self-referential); the exterior circulation bookkeeping (2 %) remains the best available, and its
error comes from the disc/strip overlap disagreement (813b). The static Stokes quadrature (3.5e-3) is itself above
the 1e-3 the amplified m = 0 directions need.

Summary of the Z₁ chase (806–814): Z₁ is set by the Kelvin edge datum along the m = 0-heavy amplified directions;
the datum is 2 % accurate and needs ≈ 1e-3; seven alternative closures were built and measured, none beats 2 %.
The fix requires the disc and strip to agree on the overlap vorticity (a redesign of the overlap handoff), and a
disc radial quadrature good to 1e-4 for circulation integrals.
