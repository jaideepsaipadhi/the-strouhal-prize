# mid_anwall — settling F1(ii) (A : Y → X₀) from the forward assembly (MIDDLE team, Sept 25)
Pure mathematics plus code reading. The only computation was a 1-second numpy evaluation of a closed form, which is also bounded by hand below. No run, no MORNING_RUNS entry.

## A. What the forward A_N is (read from ccert.py, omann.py, orbit.py)
- ccert.build: J = block matrix whose (k,k) blocks are omann.assemble(lam_e=ikΩ) + Adv(x₀), and whose (k,k−m) blocks are Adv(x_m) = assemble(U_m,W_m) − assemble(0,0). It also has a dΩ column and a phase row.
- omann.assemble, branch i==0 (r = 1): the ψ row is `A(P(0,j),P(0,j),1.0)` and nothing else. This is the Dirichlet wall row ψ(1,θ_j) = 0 as a unit row. The ω row at i==0 is Woods (it involves O(0,j), O(1,j), P(1,j)).
- The i==0 branch does not depend on U1, U2, Om0r, Om0t or lam_e. So in Adv(x_m) = asm(m) − B0 its entries cancel exactly (1.0 − 1.0 = 0). Only the diagonal block keeps the 1.
- dΩ column: orbit.resid sets G[0] = P[k][0], which does not depend on Ω. So the central difference is exactly 0 in the wall rows (Xp, Xm differ only in X[−2]).
- The phase row and drag row are rows, so they add no entries to the wall rows. The drag column hits only the i = Nr−1 ψ rows and the drag row.
**Conclusion (VERIFIED by reading):** for each harmonic k and each node j, the wall row of J is exactly the unit row e_{w}^T with w = P(0,j) in block k. So the Dirichlet wall row is present, in the gauge ψ(1,·) = 0. That is the X₀ gauge itself, not ψ = c(t).

## B. Consequence for A
(B1) Exact inverse. If A = J⁻¹, then (Ay)_w = (J A y)_w = y_w. For y ∈ Y the wall entry is 0, so Ay ∈ X₀ exactly. This is the sufficient condition of mid_fixs_wall F1(ii).
(B2) The certified A is not J⁻¹. It is A = Pc U⁻¹ L⁻¹ Pr = (J+E)⁻¹ with |E| ≤ g|L||U|. Then (Ay)_w = y_w − (E A y)_w. So the wall property holds only up to O(‖EA‖), and whether E's wall rows vanish depends on SuperLU's pivot choice. I do NOT claim they vanish. Both routes below avoid this question.

## C. Route 1: nodal projection, cost 0 in the ccert norms [PROVED]
Let Π zero the wall-node ψ entries (all k, j). Use A' := ΠA.
- On X₀, (I − Π)x = 0. So I − A'J = Π(I − AJ) on X₀. The same holds for the Lipschitz term: ΠA(DF(x) − DF(x̄)).
- The ccert X norm is sup|ψ|/r and sup W²|ω| at the nodes, plus scalars. That is a weighted sup over coordinates, and zeroing coordinates cannot increase it. So ‖Π‖_X = 1.
- Hence Z(A') ≤ Z(A), Y(A') ≤ Y(A) and the Lipschitz bound is unchanged. **C_η = 0.** Every existing ccert bound transfers verbatim, with A replaced by ΠA and ranges in X₀.
- By (B2), ΠA − A = −(I − Π)A has wall entries −(EAy)_w on Y, so A' is still an approximate inverse of the same quality.

## D. Route 2: continuous gradient norm a_k = sup W|∇ψ_k| (MID_NORMS) [PROVED, explicit C_η]
If ψ is an interpolant measured by a_k, zeroing a node is not norm-1. (The discrete hat has |η'| ~ 1/h, with h = ln100/63.) Use instead
  Pψ = ψ − c − η(r)(g(θ) − c),   with g = ψ(1,·), c = centre of the smallest disc containing g(S¹),   η(r) = max(0, 1 − (r−1)/L).
- The constant c is gauge (mid_fixs_wall F1), so a_k(ψ − c) = a_k(ψ).
- Trace: |g'| = |∂_θψ(1,θ)| ≤ |∇ψ| ≤ a/W(1,θ) ≤ a/√2 (W ≥ √2, MID_NORMS N1a). Any two points are an arc of length ≤ π apart, so diam g(S¹) ≤ πa/√2. By Jung's theorem in the plane, |g − c| ≤ M a with M = π/√6 = 1.2825. For a real trace M = π/(2√2) = 1.1107.
- Weight ratio: W(r,θ)²/W(1,θ)² = (1+r)(1+r−r cosθ)/(2(2−cosθ)) ≤ (1+r)(1+2r)/6. The θ-derivative of the second factor has sign 1−r ≤ 0, so the maximum is at cos θ = −1.
- W|∇(η(g−c))|² ≤ W²(η'²M²a² + η²|g'|²/r²) ≤ a²[(1+r)(1+2r)M²/L² + η²(1+r)(1+2r)/(6r²)].
  The second term is ≤ 1, attained at r = 1, because both η and 2 + 3/r + 1/r² decrease. The first is ≤ (2+L)(3+2L)M²/L².
**C_η(L) ≤ sqrt(1 + M²(2+L)(3+2L)/L²).**
- L = 10 (support r ≤ 11, inside the R = 100 annulus): C_η ≤ sqrt(1 + 2.76·1.6449) = **2.354** (complex), and 2.098 (real).
- L = 99: 2.099 (complex).
- Grid evaluation of the exact sup (INDICATIVE, not needed): 2.131 at L = 10, and 1.846 at L = 99.
- Lower limit: C_η ≥ ~√2·M as L → ∞, because W ~ r. So O(1) is intrinsic to the gradient norm.
**Restated Z bound (route 2):** on X₀, with A' = PA, I − A'DF(x) = P(I − A DF(x)). So
  Z' ≤ (1 + C_η) Z,  Y' ≤ (1 + C_η) Y,  Lip' ≤ (1 + C_η) Lip,  with 1 + C_η ≤ 3.354 (L = 10, complex).
The NK condition then needs 3.354 × (current margin) instead of the current margin. Route 1 avoids this entirely whenever the NK norm is the nodal ccert norm.

## E. The continuous tail of A
The tail part lives on r ≥ R and never touches r = 1, so it maps into X₀ trivially. If a gradient-norm tail/interior junction interpolant is used, route 2 applies to the block part only.

## Status
- VERIFIED (code reading): the Dirichlet wall row is present as an exact unit row in every harmonic, with zero coupling, zero dΩ entry, and the gauge ψ(1,·) = 0.
- PROVED: exact-inverse wall property (B1); route 1 with C_η = 0 in the ccert norms; route 2 with C_η ≤ 2.354 (L = 10) in the a_k norm.
- NOT claimed: that the LU-perturbed A satisfies the wall property exactly (B2). Route 1 makes this unnecessary.
- Remaining for the consumers (ASM/forward): state which X norm the final NK uses. With the nodal norm, F1(ii) is closed at no cost. With the a_k norm, carry 1 + C_η ≤ 3.354.
