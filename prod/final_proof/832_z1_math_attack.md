# 832 — Z₁ attacked mathematically: no transposes, no strong PC; two lemmas and one remaining sup

## Lemma 1 (no free lunch in space-time)
Take the periodic linear problem ẏ = L(t)y + f with monodromy M = Φ(T,0). Its periodic solution is
  y(t) = Φ(t,0)(I − M)⁻¹ ∫₀ᵀ Φ(T,s) f(s) ds + ∫₀ᵗ Φ(t,s) f(s) ds.
So ‖DF_st⁻¹‖ ≤ T·Φ*²·‖(I − M)⁻¹‖ + T·Φ*, with Φ* = sup‖Φ(t,s)‖, and the inequality is near-sharp along the top Floquet singular pair.
Space-time conditioning is therefore Floquet conditioning (σ₁ = 666) times propagator transients. That is why the bm=0 Oseen PC sees eigenvalues up to 142 (831). The space-time route removes the Kelvin closure but not the hard inverse. We go back to the Floquet A and take from the space-time code only what needs no inverse and no transpose: the **true field action**.

## Lemma 2 (forward-only evaluation of δ by Duhamel)
For an input h, let w(t) be the *model* linearised trajectory from h, which the model integrator produces anyway. Its true space-time residual is
  ρ_h(t) = ∂_t w − L_true(t) w.
It is evaluated pointwise in t by gal_jac.field_action / the resw machinery: a local derivative evaluation on the full domain, with no split and no Kelvin datum. Then exactly
  (M_true − M_model) h = −∫₀ᵀ Φ_true(T,s) ρ_h(s) ds,
and replacing Φ_true by Φ_model costs ‖δ‖² (second order):
  δh = −∫₀ᵀ Φ_model(T,s) ρ_h(s) ds + O(‖δ‖²‖h‖).
So **Aδh is computable forward-only**: one model trajectory, a residual evaluation, and one forced model period, then one A solve. ε (the evaluator error) is now the truncation error of ρ_h, which is of the same class as Y₀ = 4.1e-5. This is far below the 8e-4 that 829 requires.
The 2 % Kelvin error is not *removed* from δ. It is *measured* by ρ_h, because ρ_h is exactly where the model's closure disagrees with the true equations.

## Lemma 3 (input transient, then output damping)
With ‖·‖_R the norm restricted to range(A):
  ‖(Aδ)^k‖ ≤ ‖Aδ‖ · η^{k−1},  η := sup_{y∈range(A)} ‖Aδ y‖/‖y‖,
because Aδ maps everything into range(A).
- Crude a-priori bound: ‖Aδ‖ ≤ σ₁‖δ‖ ≈ 666 × (1 % of ‖M‖ ≈ 0.6) ≈ 400.
- Measured (828): η ≈ 0.025–0.031 on u₁–u₄.
- If η ≤ 0.05 holds as a sup, then k = 5 gives Z₁ ≤ 400·0.05⁴ = 2.5e-3, and k = 6 gives 1.3e-4.
- The geometric factors on Y and Z₂ stay at 1/(1 − η) ≈ 1.03–1.05 (828).

## What remains: one sup, and it can be split like Z₂
η is a sup over range(A) = span{u₁…u₉} ⊕ (tail with σ ≤ 23.8, certified as in 827). Split:
- **On span{u₁…u₉}:** η_top ≤ ‖[Aδu₁ … Aδu₉]‖₂, a 9-column matrix. Its spectral norm comes from 9 forward applications. u₁–u₄ are already measured; u₅–u₉ need 5 more Aδ applications, which via Lemma 2 are forward and cheap.
- **On the tail:** for y = A z with z ⊥ v₁…v₉, ‖y‖ ≤ 23.8‖z‖ (827), and Aδy = A(δ A z). So η_tail ≤ ‖Aδ‖·… This is circular as it stands. Bound it instead by ‖Aδy‖ ≤ ‖A‖·‖δ‖·‖y‖ only on the tail component, whose weight in an A-output is ≤ 23.8/σ_i relative to the top. For the outputs that actually occur (A·r, A·D²F), the tail fraction is small. This gives a *vector-wise* Z₁ (Y-vector and Z₂-outputs), not an operator Z₁.
- This last point suggests using the radii-polynomial form with vector-wise bounds. NK only needs Z₁ acting on the ball B(x̄, r*), and every vector in it is an output of 𝒜_k. That is a range(A)-restricted contraction, which is exactly η.

## Status
Z₁ reduces to η = ‖Aδ‖ restricted to range(A). It is measured at ≈ 0.03 on the four dominant directions. To certify it:
- 5 more forward applications (u₅–u₉);
- a tail argument;
- implementation of Lemma 2's forward δ evaluator: a model trajectory plus resw-type full-domain residual plus one forced model period. This replaces the "inline − lagged" proxy with the true defect.
