# DTN_HARMONIC v2: the outer operator is the steady one at every harmonic (corrected prose)

v2 by the middle team, item mid-lemma1-c3-propagate (prefix mid_c3_). This is pure mathematics; nothing was run beyond evaluating closed-form numbers. It supersedes the prose of DTN_HARMONIC.md. The finding stays the same. The symbol and every number that follows from it are corrected (C1), the zero-flux restriction is added (C2), and the U_R caveat is added (C3).

## The finding (unchanged)

`oseen_rows.build(g, M, nu)` takes only nu. Both DtN operators, Lam (the psi row) and Q (the omega row, from omdtn.py), are built from nu alone. `apply_outer_k` makes the DATA depend on k, but it applies the same STEADY operator at every harmonic. The later code omdtn_e.py builds the operator from lam_e/nu and is correct.

## C1: the correct harmonic-k symbol

The far-field operator for harmonic k (time dependence e^{ikΩt}) is ν(Δ − 2λ∂₁) − ikΩ, with λ = 1/(2ν) = Re/4 (λ = 12.5 at Re = 50). Divide by ν and take the Fourier transform in x₁. The transverse symbol is then

    γ_k(ξ₁) = √( ξ₁² + 2iλξ₁ + 2λ·ikΩ ) = √( ξ₁² + 2iλξ₁ + ikΩ/ν ).

v1 wrote `+ ikΩ` and dropped the factor 2λ = 1/ν = 25. For a general eigenvalue λ_e, the term is λ_e/ν, which is what omdtn_e.py uses (μ_e = √(λ² + 2λλ_e)). Every quantitative claim in v1 that depended on the size of the ikΩ term was therefore wrong by a factor of 25 in that term. The corrected values are below (Re = 50, ν = 0.04, Ω ≈ 0.3825, k = 1):

| quantity | v1 (wrong symbol) | v2 (correct) |
|---|---|---|
| γ_k(0) | √(kΩ/2)(1+i) | √(kΩ/(2ν))(1+i), \|γ₁(0)\| = √(Ω/ν) ≈ 3.09 |
| crossover ξ₁ where 2λξ₁ = kΩ/ν | kΩ/(2λ) ≈ 0.017 | **ξ₁ ≈ kΩ ≈ 0.38** (since 2λν = 1) |
| \|γ_k/γ₀\| at ξ₁ = 0.16 | 1.026 | ≈ √(1 + kΩ/ξ₁) ≈ **1.84** |
| streamwise decay length of harmonic k | 8λ³/(kΩ)² ≈ 6.5e5 radii | **1/(ν k²Ω²) = Re/(2k²Ω²) ≈ 171 radii** (k = 1) |

To derive the decay length, substitute e^{μx₁} into ikΩ + ∂₁ − ν∂₁² and take the downstream root μ = (1 − √(1 + 4iνkΩ))/(2ν) ≈ −ikΩ − νk²Ω² for νkΩ ≪ 1. v1's 8λ³/(kΩ)² is exactly this formula with Ω replaced by νΩ.

## What changes in the argument

1. **The error is O(1) at the scales the domain resolves.** The v1 "honest counterargument" (the symbol error is only 2.6% at the resolved scales) is false. At ξ₁ = 0.16 the steady symbol is wrong by a factor ≈ 1.84 in modulus. It is wrong by a larger factor for ξ₁ ≲ kΩ, and the crossover now lies inside the resolved range. The mechanism is therefore stronger than v1 claimed, not weaker.
2. **The direction is unchanged.** |γ₀| < |γ_k| wherever the ikΩ/ν term matters. The steady condition imposes too little decay, which makes the operator spuriously destabilised and pushes Re_c down (24 observed against 46.7).
3. **The v1 scale argument is withdrawn.** v1 claimed the mode lives at ξ₁ ~ 1e-5, five orders below the crossover, and that an R_n scan "20 → 80 out of 6.5e5" is hopeless. The true decay length is O(10²) radii, so domain size is not astronomically off. The recommendation to deprioritise the R_n scan now rests only on the operator-type argument (γ₀ is the wrong operator at every R), not on the 6.5e5 scale.
4. **The fix is unchanged in form.** Use ξ₁² + 2iλξ₁ + λ_e/ν. For the periodic orbit, λ_e = ikΩ. For the Stage B eigenproblem, λ_e is unknown, which gives a nonlinear eigenproblem solved by fixed point. omdtn_e.py already does this.

## C2: zero net flux

For k ≠ 0, the exterior problem is solvable in L² only for Dirichlet data with zero flux, ∫_{Γ_R} g·n = 0. The reason: a divergence-free field with flux Φ has ‖w‖²_{L²(r>R)} ≥ ∫_R^∞ Φ²/(2πρ) dρ = ∞ when Φ ≠ 0. So Λ_k is defined, and only needs to be defined, on zero-flux traces. Admissible truncated traces satisfy this automatically. A discrete DtN must respect it: the flux mode of the psi row (ψ = const·θ, which is multivalued) must be excluded for k ≠ 0, and the pressure constant pairs to zero. The proof is in MID_DTN_TRANSFER.md.

## C3: the cutoff flow U_R

Lemma 1 (MID_LEMMA1_v3) transfers to the truncated problem through U_R = e₁ + ∇^⊥(χ_R ψ̄). The ψ̄-correction is O(C_D/ℓ) and does not decay in R, because Ψ_A → C_D/2 ≈ 0.7 (wake flux deficit). The cutoff width must therefore scale with R; we take ℓ = R/2. The resulting margin condition, with numbers, is in MID_LEMMA1_v3 §6b.

## Predictions (unchanged, still falsifiable)

With the correct symbol, at fixed R_n = 20 and M = 56:
1. Re_c moves substantially upward.
2. Drag does not move (k = 0).
3. The Strouhal number moves only slightly.
