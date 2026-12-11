# 828 — The defect-correction factor on the vectors that matter: ≈ 1.03 (Z₂ side) and ≈ 1.0006 (Y side)

Gap found while auditing 816/820: the factor 1.06 on Y and Z₂ came from the asymptotic 1/(1 − ρ(Aδ)) with ρ = 0.054. The actual factor with 𝒜_k = Σ_{j<k}(−Aδ)^j A is ‖Σ_j (−Aδ)^j y‖/‖y‖ on the vector y that 𝒜_k acts on. Aδ is strongly non-normal: 807 found ‖Aδ v₃‖ ≈ 5 per unit input along A's top *input* direction. If that transient applied, the factor would be about 6 and the budget would go to ≈ 1.2.

That transient is on the input side, but Y and Z₂ only feed Aδ with *outputs* of A. Measured (δ = inline − lagged Schur gap, the pessimistic proxy used for ρ; fac.sh):

| start vector y | ‖Aδ y‖/‖y‖ | ‖(Aδ)² y‖/‖Aδ y‖ |
|---|---|---|
| u₁ = top left singular vector of A (dominant output of A·D²F) | **0.025** | 0.087 |
| A·r (Y-side vector) | **0.0006** | — |

So:
- Y(𝒜_k) = ‖A r‖·(1 + 6e-4 + …), with factor 1.0006.
- The Z₂ factor is ≈ 1 + 0.025 + 0.025·0.087 ≈ **1.027** along the dominant output. That is below the 1.06 used in 820–827, so the budget estimate stands with a little room: 0.200·1.027/1.06 ≈ **0.194 vs 0.28**.

Caveat: the Z₂ factor is measured on u₁, not proven as an operator bound on all of range(A·D²F). Outputs along u₂…u₉ and the tail have not been checked individually. One Aδ application costs about 70 min (two Schur-map solves and one A solve), so u₂–u₄ would take about 3.5 h.

**Addendum (u₂–u₄).** One step of ‖Aδ u_i‖/‖u_i‖: u₂ **0.031**, u₃ **0.024**, u₄ **0.029**, alongside u₁ 0.025.
Each of the four dominant output directions of A, which carry σ₁…σ₄ = 666, 328, 283, 152, is damped by Aδ to 2.4–3.1 %. The input-side transient (≈ 5 along v₃, 807) does not reach A's range.

Z₂ factor ≤ 1 + max_i ratio + O(ratio²) ≈ **1.03**. Budget: 0.200·1.03/1.06 ≈ **0.195 vs 0.28 (margin ≈ 1.44)**.
