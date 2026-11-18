# 387 — Lemma T′: a localised sectorial tail lemma. The wall shear and the free-stream speed no longer multiply each other

Status: 2026-11-18. Refereed (a388/387_388_REFEREE.md): lemma ACCEPT; numbers AMEND, R387-1: separated shear layer ⇒ k₀ ≈ 40–60 (IND), decided by orbit enclosures of (Ū, σ, g).

## 0. The flaw in Lemma T
Lemma T's threshold k₀Ω > G + C_U√(s/ν) multiplies **C_U = sup|U|**, which lives outside the boundary layer, by **s = sup strain**,
which lives at the wall (s ≈ G_W/2). These two never occur at the same point: U = 0 on the wall, and the strain is O(1) where |U| ≈ 1.5.
The product comes only from bounding ⟨U·∇u, Hu⟩ by sup|U|·‖∇u‖·‖u‖ and then bounding ‖∇u‖ with the global sup s.
(384 tried to beat this with Hardy at the wall and failed. The fix is simpler: keep the spatial distribution of |u|².)

## 1. Lemma T′
Setting and notation as in 04: L u = ∂_t u + P[U·∇u + u·∇U] − νΔu on 2π/Ω-periodic, divergence-free u, u = 0 on ∂B, u in range Q_{k₀}.
Define the **pointwise, time-sup** functions on 𝒟:

  Ū(x) = sup_t |U(x,t)|,  g(x) = sup_t ‖∇U(x,t)‖_op,  σ(x) = sup_t max(0, −λ_min sym∇U(x,t)),

and let 𝓚 ⊂ ℝ³ be the closed convex hull of {(g(x), Ū(x)², σ(x)) : x ∈ 𝒟}. Put

  T* := sup_{(γ, b, c) ∈ 𝓚} [ γ + √(b c / ν) ].

**Lemma T′.** If β := k₀Ω − T* > 0, then for u ∈ range Q and f = Q L u,
  ‖u‖ ≤ (‖f‖/β)·((c₀ + √(c₀² + 4))/2)²,  c₀ = C_U/√(νβ),  C_U = sup Ū.

**Proof.** Let x = ‖u‖_{L²(𝒟×𝕋)} and a = ‖f‖. Define the probability measure μ(dx) = ‖u(x,·)‖²_{L²(𝕋)} dx / x² on 𝒟.
1. Energy pairing (as in 04): ⟨∂_t u, u⟩ = 0, ⟨U·∇u, u⟩ = 0, ⟨u·∇U, u⟩ ≥ −∫∫σ(x)|u|² = −x²∫σ dμ. Hence
   ν‖∇u‖² ≤ a x + x² ∫σ dμ.
2. Hilbert pairing. H acts in t only, isometrically on L²(𝕋) at each fixed x (range Q). So:
   - |⟨U·∇u, Hu⟩| ≤ ∫_𝒟 Ū(x) ∫_𝕋 |∇u||Hu| dt dx ≤ ‖∇u‖ · (∫ Ū(x)² ‖Hu(x,·)‖²_{L²(𝕋)} dx)^{1/2} = ‖∇u‖ · x (∫Ū² dμ)^{1/2};
   - |⟨u·∇U, Hu⟩| ≤ ∫ g(x) ‖u(x,·)‖ ‖Hu(x,·)‖ dx = x² ∫ g dμ;
   - the ∂_t and νΔ terms are as in 04. Hence k₀Ω x² ≤ a x + x²∫g dμ + x‖∇u‖ (∫Ū²dμ)^{1/2}.
3. Insert ‖∇u‖ ≤ √(a x/ν) + x √(∫σdμ/ν):
   (k₀Ω − ∫g dμ − √(∫Ū²dμ · ∫σdμ / ν)) x ≤ a + (∫Ū²dμ)^{1/2} √(a x/ν).
   The moment vector (∫g, ∫Ū², ∫σ)(μ) lies in 𝓚, so the bracket is ≥ β, and (∫Ū²)^{1/2} ≤ C_U. This is 04's quadratic in √x, with the same solution. ∎

Remarks.
- T* ≤ G + C_U√(s/ν) always (take the coordinate-wise sups), so **Lemma T′ is never worse than Lemma T**.
- φ(γ, b, c) = γ + √(bc/ν) is concave, so T* is a **finite-dimensional concave maximisation** over the convex hull of the range of three
  scalar fields. With cell enclosures of (g, Ū², σ) from x̄ (arb boxes, as for C_U^W in v100), 𝓚 ⊂ hull of the box corners and T* is
  bounded by a small LP/concave program. **No new PDE estimate is needed.** The certification inputs are the same sups as Lemma T, kept
  per cell instead of globally.
- By Carathéodory the maximiser is supported on ≤ 4 points. In the model below it is 2 points: the wall (σ big, Ū = 0) and the free
  stream (Ū big, σ small).

## 2. Numbers (model profile, IND)
Boundary layer U_t = U_e(1 − e^{−d/δ}), δ = U_e/G_W, U_e = 1.5; off-wall floors g ≥ 2.5, σ ≥ 1 (or 4 and 2 as a stress test).
T* by Frank–Wolfe on a 600-point d-grid (converged; maximiser = {wall 64 %, free stream 36 %}):

| | Lemma T: T, k₀ | **Lemma T′: T*, k₀** |
|---|---|---|
| Re 50 (G_W 9.6, ν 0.04, Ω 0.3825) | 26.0, 68 | **15.4, 40** (stress test 16.6, 43) |
| Re 65 (G_W 11, ν 2/65, Ω 0.4392) | 31.1, 71 | **18.1, 41** |

## 3. Consequences
- **Re 50 (386):** the certified band ends at max(k_c ≈ 47–53, k₀ ≈ 40–43), so it is street-bound at ≈ 50, **not wall-bound at 66**.
  About 16 fewer certified harmonics, ≈ 40–70 pod-h (IND). The wall question of 384 is resolved without any wall analysis.
- **Re 65:** k₀ 71 → 41, but the band there ends at the street-coupling k ≈ 120. No change in cost; it still favours Re 50 (386).
- The remaining binding quantity at Re 50 is again the street coupling k_c ∝ Λ/(νΩ). Lemma T′'s localisation idea (keep the
  spatial measure) applies there too: the street amplitude Λ(x) is large only in the near wake, and g₁ is a global
  symbol bound. This is the natural 388.

## 4. What must be certified
Cell enclosures of Ū, g, σ on 𝒟 (time-sup over the orbit's trigonometric polynomial, as already done for C_U^W). The wall cells carry
σ ≈ G_W/2 with Ū ≈ G_W·d ≈ small, and that pairing is exactly what T′ exploits. The 04 note on converting from L² to X still applies
unchanged (Lemma T′ has the same output form).

## 5. Self-referee
- Step 2: the Cauchy–Schwarz is first in t at fixed x (H unitary on L²(𝕋) at each x), then in x. Using time-sup functions makes this
  valid for time-dependent U. ✓. P drops out as in 04 (Hu is solenoidal and vanishes on ∂B). ✓
- Step 3: same algebra as 04 with g, σ, Ū² replaced by μ-moments; the moment vector of a probability measure lies in the closed convex
  hull of the range. ✓
- Concavity of φ: √(bc) is concave on ℝ²₊ (geometric mean), plus a linear term. ✓ So the Frank–Wolfe optimum is global for the model.
- Weak points: the model (exponential layer, floors) is IND, and it is the inputs, not the lemma, that determine the gain. The real near-wake shear layers
  have σ ~ 1–3 where Ū ~ 1; the stress test (4, 2) moves k₀ only 40 → 43. The separation region (Ū small, σ moderate) is harmless for φ.
- Verdict: **ACCEPT. Lemma T′ PROVED; the numbers are IND pending orbit enclosures.**
