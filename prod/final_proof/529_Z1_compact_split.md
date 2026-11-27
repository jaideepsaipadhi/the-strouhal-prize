# 529 — Z₁ route: never split the advection. Coercive C = ∂_t + U·∇ − νΔ is kept whole; only the stretching S = (·)·∇U is truncated.

## Measured: velocity defect against the free stream (R48M176 orbit, max over θ and 8 times; `deficit.py`)
| r | 1.5 | 3 | 5 | 8 | 12 | 20 | 30 | 40 | 47 |
|---|---|---|---|---|---|---|---|---|---|
| max\|U − U∞\| | 1.06 | 1.12 | 1.06 | 0.91 | 0.72 | 0.48 | 0.36 | 0.29 | 0.27 |

So even a flow-aligned (Oseen-diagonal) split of the advection needs cell Péclet |U − U∞|h/ν ≲ 1:
- h ≲ 0.04–0.15 over r ≲ 20;
- about 10⁶ spatial points × 21 time harmonics.

That is not feasible here. **Every split that cuts through the advection term inherits the cell-Péclet constraint (528).**

## The way around it: the cut only goes through a zeroth-order, non-skew term
DF v = ∂_t v + U·∇v + v·∇U − νΔv (velocity form) = **C v + S v**, with C = ∂_t + U·∇ − νΔ and S v = v·∇U.

1. **C is accretive, with a rigorous inverse bound.** For time-periodic v with v = 0 on the wall:
   - Re⟨∂_t v, v⟩ = 0;
   - Re⟨U·∇v, v⟩ = ½∫(U·n)|v|² over the outflow, which is ≥ 0 on a truncated domain and 0 on the full exterior;
   - so Re⟨Cv, v⟩ ≥ ν‖∇v‖².

   Hence **‖C⁻¹‖_{V′→V} ≤ 1/ν = 25**, with no resolution assumption.
   Any numerical solve w̃ ≈ C⁻¹f has the a-posteriori bound ‖C⁻¹f − w̃‖_V ≤ ‖f − Cw̃‖_{V′}/ν. That is a residual. It is Péclet-free as a bound;
   resolution only affects how small the residual is.
2. **DF = C(I + K) with K = C⁻¹S.** S is zeroth order and localized where |∇U| is large: near the body, the shear layers, and the wake.
3. **The truncation is done on S only.** K_N = C⁻¹ S P_N.
   - **Angular/radial tail:** ‖K − K_N‖ ≤ (1/ν)·sup_r |∇U(r)|·ℓ_T(r)². Here ℓ_T is the tail length scale: r/M angularly, H/p radially.
     The 528 §1 numbers give sup |∇U| r²/M² ≈ 2e-3 at M = 176 (wake) and M = 96 (zone r < 8), so the angular tail is **≈ 2e-3/0.04 = 0.05**.
     Radial: check the graded element sizes against |∇U| near the body. The zone/grade was built for this resolution, but it still has to be checked.
   - **Time tail, k > K_t:** ∂_t is skew, so it gives no coercivity. Decay comes from the resolvent: ‖(ikΩ + U·∇ − νΔ)⁻¹‖ is worst at the
     advective resonance κ ≈ kΩ/|U|, where viscosity gives νκ². So the time tail is ≲ |∇U|·|U|²/(ν k² Ω²). At the body region, |∇U| ≈ 3 and |U| ≈ 0.5:
     ≈ 128/k². **For 0.1 this needs K_t ≈ 36**, against K = 10 now. Keeping only the k ≤ K_t time content in P_N costs ×3.6 in the time direction.
     This is a crude worst case: S is localized where |U| is small at the wall, so the true number is probably lower.
4. **Z₁ = ‖(I + K_N)⁻¹(K − K_N)‖ ≤ ‖(I + K_N)⁻¹‖·ε_tail**, where ε_tail is the sum of the three tails, plus the a-posteriori solve terms.
   - ‖(I + K)⁻¹‖ = ‖DF⁻¹C‖ ≈ ν·b ≈ 0.04·300 = **12**, dominated by the Hopf amplitude mode.
   - Angular tail alone: 12·0.05 = 0.6 < 0.71, which only just passes. At M = 256, the angular part is 0.026 → Z₁ ≈ 0.3.
   - With ε_tail ≤ 0.03 overall, Z₁ ≈ 0.36 and **(1 − Z₁)² = 0.41 > 2Y₀bL = 0.086. NK closes with about 5× margin.**

## What the certificate now reduces to
- **(a)** ‖(I + K_N)⁻¹‖ ≤ 12-ish, as a rigorous finite-dimensional bound. K_N is finite rank, and P_N is localized to supp ∇U.
  This is the b computation moved into a well-posed finite-dimensional setting: no advective cut.
- **(b)** The K_N columns: C-solves of S φ_j, each with a residual/ν error bound. The count is dim P_N, so P_N must be small. Choose it adaptively:
  κ_c(x) = √(|∇U(x)|/(ν ε)), which is large only near the body. This is not the gal band.
- **(c)** Y₀ = ‖(I + K_N)⁻¹C⁻¹F(x̄)‖. C⁻¹F is one solve with an a-posteriori bound, and the result can be checked against the 527 proxy.
- **(d)** The time tail, which needs K_t ≈ 36 or a sharper localized resolvent bound. This is the main new cost driver.

## gkc
1. **Polar band/tail split** (gal's Galerkin inverse as A): **killed** by the cell Péclet number of the cut (528).
2. **Oseen-diagonal exterior split:** **killed** by the residual cell Péclet |U − U∞|h/ν over r ≲ 20, which needs about 10⁶ points.
3. **C(I + K) with the cut only on S:** **alive.** Péclet-free; costs are (a), (b) and the time tail.
4. **Next step:** dim P_N from κ_c(x), and the sharp time-tail bound using |U| small where |∇U| is large, since U = 0 at the wall.
