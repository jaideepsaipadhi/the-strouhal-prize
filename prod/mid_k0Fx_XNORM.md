# mid_k0Fx_XNORM: how Lemma 1' (a(h)+b(h)) matches ASM ‖·‖_X (item mid-k0F-Xnorm-match)
Pure math. Nothing was run and there is no MORNING_RUNS entry. This settles MIDDLE_LOG caveat C3 on mid-k0F-harmonics ("sum vs max of a,b not checked against ASM §9.1").
Notation: mid_k0Fh_HARMONICS §1, which gives abar, bbar, â, b̂, a(h), b(h) and W² = (1+r)(1+d) ≥ 1.

## 1. The finite block: c = 1 exactly [PROVED]
ASM_THEOREM §8.2 (l.229), §9.1 and §10.2 all define ‖x‖_X as the SUM of the seminorms a+b+c+d+e plus the graph terms ‖𝓛₀ω‖_Y, |Ω| and |D|, and every one of these is ≥ 0. So, for h ∈ X_fin (with the §9.1 weights, W|∇ψ_k| and W²|∇ω_k|):
  a(h) + b(h) ≤ ‖h‖_X.
It follows that
  abar·b(h) + a(h)·bbar ≤ max(abar,bbar)(a(h)+b(h)) ≤ **1**·max(abar,bbar)·‖h‖_X,
and in the same way F₀ ≤ max(â,b̂)·‖h‖_X.
- The constant is c = 1. It is optimal for any inequality that uses only a+b ≤ ‖h‖_X: when a = 0 and abar ≥ bbar, the middle inequality is an equality.
- If some file used a MAX of the seminorms instead (max(a,b,…) ≤ ‖h‖), then c = 2 would be optimal (take a = b). ASM uses the SUM, so c = 1 applies and the "constant doubles" warning (MIDDLE_LOG l.1867) does NOT trigger.
- Condition: X must still contain a and b with the §9.1 weights. Under R-b/KW (§10.4b, §10.2-KW), a₁ is weighted by Ŵ²V and the k≠0 ω-seminorm by Ŵ³V. In that case, c = 1 must be multiplied by the weight ratio sup W/(Ŵ²V) · sup W²/(the ∇ω weight that R-b actually carries). That ratio is exactly the factor already computed in §10.2-KW (e.g. √2(1+r)^{-1/2-σ} ≤ 1 for the mixed products). This is NOT re-derived here. The asm_ side must state which ∇ω_k seminorm R-b keeps for k ≠ 0.

## 2. The tail block in the max norm: sup form fails, c = ∞ [PROVED]
ROUTE_B_RESIDUAL l.205 gives ‖h‖_X = max(‖Ph‖_fin, κ‖Qh‖_{H¹}). The seminorms a and b are ℓ¹ sums over harmonics, so a(h) = a(Ph) + a(Qh), and likewise for b. The Ph part is covered by §1. For the Qh part:
**Claim.** No constant c satisfies b(Qh) ≤ c‖Qh‖_{H¹}, and none satisfies a(Qh) ≤ c‖Qh‖_{H¹}.
Proof (scaling and translation). Fix φ ∈ C_c^∞(B₁) and set ψ_δ = φ((x−x₀)/δ), placed in one tail harmonic m.
- In 2D, ‖∇^jψ_δ‖_{L²} = δ^{1−j}‖∇^jφ‖_{L²}. So ‖∇^⊥ψ_δ‖_{H¹} ≤ Cδ^{-1} for δ ≤ 1.
- On the other hand, sup|∇ω_δ| = sup|∇³ψ_δ| = δ^{-3} sup|∇³φ|.
- Ratio ≥ c′δ^{-2} → ∞. With δ fixed and |x₀| → ∞, the ratio also grows like W(x₀)² for b and like W(x₀) for a, because the H¹ norm is translation-invariant.
- Harmonics add a third failure: a finite ℓ² sum does not control a ℓ¹ sum.
∎
Consequence: Lemma 1' in its W³-sup output form CANNOT take tail inputs, whatever κ is. Of the two remedies in ASM §2.2 (l.70), the "X_tail ↪ sup-weighted norm" remedy is FALSE for H¹. Only the fixed-point / Schur route is viable, with the tail measured in the energy pair H¹ → H⁻¹.

## 3. The tail coupling in the energy pair: the constant [PROVED]
Every field here is divergence-free: div ū′ = div h = 0 (HARMONICS §0). Hence
  (ū′·∇)h + (h·∇)ū′ = div(ū′⊗h + h⊗ū′).
Its k-th harmonic is div Σ_j (v̄_j⊗h_{k−j} + h_{k−j}⊗v̄_j). This gives
  ‖(·)_k‖_{H⁻¹} ≤ ‖Σ_j(…)‖_{L²} ≤ 2 Σ_j sup|v̄_j|·‖h_{k−j}‖_{L²}.
Apply the weighted Young inequality ℓ¹ * ℓ² → ℓ² (valid because ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|}, ρ ≥ 1), then use ‖·‖_{L²} ≤ ‖·‖_{H¹} and W ≥ 1:
  **‖N_lin(Qh)‖_{ℓ²_ρ H⁻¹} ≤ 2·abar₀·‖Qh‖_{ℓ²_ρ H¹} ≤ (2·abar/κ)·‖h‖_X**,
where abar₀ := Σ_j ρ^{|j|} sup|v̄_j| ≤ abar.
- This bound uses only ā (velocity). The vorticity term h·∇ω̄ is absorbed by the divergence form, so bbar does not enter.
- Scope caveat: the H⁻¹ pairing used here is the one the round 7 closure ‖𝓓⁻¹‖_{H⁻¹→H¹} ≤ 1/μ uses. The domain is the one on which 𝓓 is posed, and the constant is domain-free.

P → Q cross term (Ph entering tail rows). On a bounded computational annulus A (1 ≤ r ≤ R):
  ‖Ph_m‖_{L²(A)} ≤ |A|^{1/2} sup W|Ph_m|, with |A| = π(R²−1).
So the cross-term constant is 2·abar₀·√(π(R²−1))·‖h‖_X (into the tail H⁻¹ rows, before the κ scaling).
- On the unbounded exterior this cross term FAILS: ‖W^{-1}‖_{L²(ℝ²∖D)}² = ∫ r dr dθ/((1+r)(1+d)) diverges logarithmically, since the angular integral of 1/(1+d) is ≍ log r / r.
- The ℬ/𝒞 blocks must therefore be posed on the bounded annulus, or the exterior coupling must stay in the sup form of §1.

## 4. Summary table (inputs → outputs, constant c on max(·)‖h‖_X)
| input | output | c | status |
|---|---|---|---|
| X_fin | W³-sup rows (ρ-summed or k=0) | 1 (on max(abar,bbar); max(â,b̂) for k=0) | PROVED, needs the §9.1 weights |
| X_fin, if X used max-of-seminorms | same | 2 | PROVED (not the ASM choice) |
| X_tail (κH¹) | W³-sup rows | ∞ | PROVED (counterexample) |
| X_tail | ℓ²_ρ H⁻¹ tail rows | 2·abar₀/κ ≤ 2abar/κ | PROVED |
| X_fin | tail H⁻¹ rows, bounded annulus | 2·abar₀·√(π(R²−1)) | PROVED; exterior version FALSE |

## Open
- (O1) Which ∇ω_k (k ≠ 0) seminorm R-b keeps (asm_). The weight ratio of §1 is conditional on this.
- (O2) The ASM §2.2 "X_tail ↪ sup" option must be struck (§2). Its replacement is the Schur route with the tail rows in H⁻¹, and κ is chosen to balance 2abar/κ against the ℬ block.
- (O3) The values of abar₀, abar and bbar (forward team).
