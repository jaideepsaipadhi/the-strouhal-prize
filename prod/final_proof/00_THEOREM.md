# 00 — Theorem and conventions (Re = 65)

## Conventions

These are the same as ASM_THEOREM §0, except for the Reynolds number.

- **Geometry and flow.** Unit cylinder B = {|x| ≤ 1}, with diameter d = 2. The exterior domain is 𝒟 = ℝ² \ B, and the free stream is U∞ = e₁.
- **Reynolds number.** Re = U∞ d/ν = 2/ν. **At Re = 65, ν = 2/65 = 0.0307692…**
  - The prize allows any Re in range; Professor Scott confirmed that one Re suffices.
  - Every constant inherited from the Re = 50 files must be re-certified at this ν (see 02_LEAF_LEDGER).
- **Time and frequency.** Time is rescaled to s = Ωt ∈ 𝕋. The Strouhal number is St = Ω/π, and the drag coefficient is C_d = D, the time-mean force, since ½ρU²d = 1.
- **Form of the equations.** Vorticity–streamfunction: u = ∇^⊥ψ with ψ the total streamfunction (u₁ = ψ_y, u₂ = −ψ_x), and ω = ∂ₓu₂ − ∂ᵧu₁ = −Δψ.
- **Symmetry.** S : (x₁, x₂, t) ↦ (x₁, −x₂, t + T/2).
- **Wake weight.** W(x) = √(1+r)·√(1+r−x₁).

## Theorem (target)

Let ν = 2/65. There exist Ω* ∈ [Ω̄ ± r_Ω] and a smooth solution (u, p) of the incompressible Navier–Stokes equations in 𝒟 × ℝ, with u = 0 on ∂B and u → e₁ as |x| → ∞, such that:

1. u is 2π/Ω*-periodic and not steady (r < ‖ω̄₁‖).
2. u ∈ Fix(S).
3. u lies within distance r of an explicit x̄ in the norm X of 01_NK_FRAMEWORK. That norm is R1, the k = 0 norm adopted in ASM_THEOREM §12.
4. St* = Ω*/π ∈ [(Ω̄ − r_Ω)/π, (Ω̄ + r_Ω)/π].
5. (Corollary) The time-mean drag coefficient satisfies C_d ∈ [D̄ ± r_D].

Expected values, INDICATIVE, not part of the theorem (the prize imposes no St range): St ∈ [0.139, 0.146] (R=100 orbit 0.1405; R=200 degree-14 orbit ⟨FINAL⟩; FreeFEM 0.1442; Williamson fits 0.139–0.141), C_d ∈ [1.38, 1.47]. The domain/resolution split of the R=100/200 gap is open (252). Items 4 and 5 are whatever the certificate encloses.

## Referee note (2026-09-26)
The Re = 50 → 65 change touches the statement only through ν. None of the structural lemmas (the NK theorem, F exactly quadratic, Lip(DF) ≤ 1, Fix(S) invariance, decay) used Re = 50, and I checked them for ν-dependence.
