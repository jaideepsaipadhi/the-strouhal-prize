# 774 — Correction to 773's option (2), and the m = 0 weak form written out term by term

## (2) is not a new closure
773 proposed adding "d/dt ψ₀(R) = −∫ ∂_t u_θ dr" as an extra implicit row. With ψ₀(1) = 0 (no-slip gauge),
ψ₀(R) = −∫₁^R u_θ dr holds identically for the disc's own state, so that row carries no information. Making ψ₀(R)
an unknown requires one boundary condition at R to replace the Dirichlet one, and the only physical candidate is
Kelvin, ψ_{0,r}(R) = −u_R. That is exactly the slope pivot (option (1)). The two options are the same; only (1)
exists.

## The m = 0 problem with ψ_r(R) prescribed
Unknown ψ(r, t) on [1, R], ω = −Δ₀ψ, Δ₀ = ∂_rr + r⁻¹∂_r. Conditions:
- at r = 1: ψ = ψ_r = 0;
- at R: ψ_r = −u_R(t) (Kelvin), plus one vorticity condition (Oseen row B: ω_r = −λω + (λ/2)(ω₁ + ω₋₁)(R) − ω_t).

Test space: φ(1) = φ_r(1) = 0, **φ_r(R) = 0, φ(R) free** (the vertex function is the new test direction).

Momentum in vorticity form, tested and integrated by parts once in the time-derivative term and twice in the
viscous term:

  ∫ ψ_tr φ_r r dr − R ψ_tr(R) φ(R)                             (time derivative: ⟨−Δψ_t, φ⟩)
  + ν ∫ Δψ Δφ r dr + ν R [ (Δψ)_r φ − Δψ φ_r ]_R                 (viscous: ⟨νΔ²ψ, φ⟩ up to sign)
  = −⟨N, φ⟩                                                       (advection, strong form at quadrature points)

With φ_r(R) = 0 the bracket reduces to νR (Δψ)_r(R) φ(R) = −νR ω_r(R) φ(R). Inserting Oseen row B:

  −νR ω_r(R) φ(R) = νR [ λ ω(R) − (λ/2)(ω₁ + ω₋₁)(R) + ω_t(R) ] φ(R).

The boundary contributions on the vertex test equation are therefore
  (a) −R ψ_tr(R) φ(R) = **+R u̇_R φ(R)**: known data once u_R is prescribed, so it goes to the right-hand side
      as −R u̇_R;
  (b) νR λ ω(R) φ(R): implicit, diagonal in m;
  (c) −νR (λ/2)(ω₁ + ω₋₁)(R) φ(R): explicit, couples m = ±1;
  (d) νR ω_t(R) φ(R): a Mass-type term, i.e. Mass += νR (lapR) on the vertex row.

580's table has "M0S = Oseen row B on the m=0 vertex test", which is (b)+(c)+(d). Its last line is "+ the Mass
boundary term R ψ_tr φ(R) with prescribed ψ_r → ≈ 1.0 (both signs)". By the derivation above, that term is (a).
With ψ_r prescribed it is **data**, not a Mass entry: ψ_tr(R) = −u̇_R is known and must not multiply the unknown.
If it was added as Mass[p, ·] with ψ_r's row, it reintroduces the eliminated slope dof into the vertex equation
through the slope pivot's column, so the prescribed value is counted twice. That reads as a probable cause of
580's "≈ 1.0" and of 772's growth with M0S alone (where (a) is simply missing).

Prediction: with the slope pivot, M0S, and (a) as a right-hand side −R u̇_R φ(R) (zero when Kelvin is cut), the
homogeneous run (u_R ≡ 0) should be stable, unlike 772b's 2.2 per period. If 772b's instability persists with
u_R ≡ 0 (so (a) ≡ 0), the defect is elsewhere: (b)–(d)'s implementation, or the natural ω-term νRΔψφ_r, which
vanishes only if the vertex basis function has φ_r(R) = 0 exactly. Measured: B1[vertex] = 5.6e-4 at the
outermost quadrature radius 47.992, not at R.

Next, in that order (each a cheap power-growth test, ~10 min):
1. 772b already is the homogeneous test, and it is unstable. So check φ_r(R) of the vertex function at R exactly,
   from cvec2's endpoint fit (v1[337]).
2. Read libdisc's M0S block (l.217–220) against (b)–(d): the injection index is PIV[1] = 337 (the vertex), the weight
   vector wv = LR with wv[q0] = 0. Compare the signs with the derivation.
