# 494 — Y without global refinement: velocity-form dual residual + Galerkin orthogonality

The jumps in 493 are jumps of ψ‴. They make the strong *vorticity* residual singular, with layers ν[∂_rΩ]δ_Γ on every node circle Γ. That was the wrong residual to look at. Measured in the right norm, the orbit we already have may be close to good enough, and the norm itself says where extra resolution has to go.

## 1. Put Y in the momentum equation, in V′
Let V be the time-periodic, divergence-free H¹₀ velocity space that the certificate's X-norm already controls, and V′ its dual. Define

  Y := ‖R‖_{V′},  ⟨R, v⟩ = ∫∫ (∂_t ū + ū·∇ū)·v + ν ∇ū : ∇v.

The pressure drops out because v is divergence-free. Smoothness needed:
- ū = ∇^⊥ψ with ψ ∈ C² across nodes, so ū ∈ C¹. Measured: [Ω] ~ 1e-8 at every node (493 table), so ∇ū is continuous.
- Integrating ν∇ū:∇v by parts *elementwise* therefore leaves **no interface terms**: [ν∂_n ū] = 0 up to the 1e-8 level, and that level is itself a computable, negligible edge term.
- So R is an elementwise bounded function: the strong momentum residual R_K = ∂_tū + ū·∇ū + ∇p̄ − νΔū on each element K, with p̄ the pressure of ū.
- No δ-layers. The ψ‴ jumps that dominated 493 appear only through Δū inside elements, as a bounded quantity.

## 2. Galerkin orthogonality gives a local, computable bound
gal's Newton solution satisfies ⟨R, v_h⟩ ≈ 0 for every v_h in its test space V_h. The weak residual is 6.6e-8. V_h is radial gal elements × |m| ≤ M × |k| ≤ K. Hence, for every v ∈ V,

  ⟨R, v⟩ = ⟨R, v − Π_h v⟩ + O(6.6e-8 ‖v‖)

  ≤ Σ_K ‖R_K‖_{L²(K)} ‖v − Π_h v‖_{L²(K)} + (tail),

  ‖v − Π_h v‖_{L²(K)} ≤ C_I (h_K / p_K) ‖∇v‖_{L²(K)}   (radial direction)

  for the θ, t part: ≤ ‖∇v‖ / (M+1) and ≤ ‖∂_t v‖ / ((K+1)Ω).

C_I is an explicit polynomial-approximation constant: Babuška–Suri, with C_I ≤ 1/π for L² projection onto degree p on an interval, up to the change of variables. So

  **Y ≲ C_I [ Σ_K (h_K/p_K)² ‖R_K‖²_{L²(K)} ]^{1/2} + ‖Q_{M,K} R‖_{V′} + 6.6e-8,**

where Q_{M,K} is the part of R outside the kept angular and temporal modes, which is bounded directly.

What this buys:
- **Local:** each element's contribution is separate, so the estimate itself says which elements to enrich.
- **Cheap:** R_K is a strong residual of ū, evaluated by quadrature. No linear solve, no new orbit.
- **No layers:** the 2.8e-2 jump at r = 12 enters only through ‖R_K‖ on the two neighbouring elements.

## 3. What size of Y is needed
Rough NK closure with the radii polynomial: Y‖A‖ ≤ ρ and 2Z₂‖A‖ρ < (1 − Z₁)², so Y ≲ (1 − Z₁)² / (2Z₂‖A‖²). With
- ‖A‖ ~ 1/δ = 10 (spectral gap of the certified operator),
- Z₂ ~ C_S/ν ≈ 25 (the bilinear form in X, ν = 0.04),
- 1 − Z₁ ≈ 0.5,

the requirement is Y ≲ 1e-4. Each constant is uncertain by a factor of a few, so **plan for Y ≈ 1e-5.**

## 4. What size of Y the current orbit probably has
Inside an element, νΔū carries the ψ‴ error. A crude model uses ‖R_K‖ ≈ ν × (half the node jump of ∇Ω) × √area. On the worst elements, [8.01, 12] and [12, 18.77], the jump is about 2.8e-2, so ‖R_K‖ is about 6e-4 per unit area, and h/p ≈ 0.4–0.7. This gives

  Y ≈ (1/π)(0.6)(6e-4)√(area fraction) ≈ 1e-4.

That is borderline. The elements on [1, 5.34] contribute below 1e-6, since their jumps are ≤ 1e-3 and h/p ≤ 0.18.

## 5. Consequence: refine 2–3 elements, by p, not the whole mesh
- The estimate is dominated by two or three elements on [8, 19].
- Raising p from 10 to 14 on those elements cuts (h/p)‖R_K‖ by roughly (h/2p)^4 × (14/10)². For h/2p ≈ 0.25 to 0.35, that is a factor of 50–200, which takes Y to about 1e-6.
- Cost: about +4 radial dofs per element × (2M+1)(2K+1) = 5.4e3, so about +16k unknowns for three elements (n ≈ 293k).
- That fits where G12:3.5:25:7 (293k) did not because of its memory overhead. If needed, drop M to 96 on [1, 2.35], where 493 shows the θ content dies out.

Compare 493's estimate of about 450k for h-refinement everywhere: p-refinement on the flagged elements is about 4× cheaper in new unknowns.

## 6. Integrator side (stage 3), for the record
The certificate linearises about the *same* ū. Its coefficient ∇Ω̄ is piecewise smooth with jumps on the node circles 1.54, 2.35, 3.55, 5.34, 8.01 and 12. A bounded discontinuous coefficient is harmless for the operator. It is fatal only for global Chebyshev collocation (493, Gibbs at 6e-4). So integ1 becomes a spectral-element stepper with breaks at those six radii. That costs one interface condition per break and nothing else, and collocation is then exact for the coefficient's piecewise structure.

## Order of work (cheap first)
1. **Residual estimator, float.** Evaluate R_K per element by quadrature from the gal coefficients and the gal lift samples. Then evaluate the bound of §2. One script, no solves. It confirms or kills the ~1e-4 estimate and ranks the elements.
2. p-enrich only the elements it flags, then re-converge. Seed from Lg6; the prolongation is exact for p-refinement, so this avoids the |R| = 1.6 start of the h-refined run.
3. Spectral-element breaks in integ1.
