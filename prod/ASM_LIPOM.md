# ASM_LIPOM — Ω-uniform bounds for the exterior (DtN) terms of DF (assembly item asm-lip-omega-ball, prefix asm_lipom_)
Pure mathematics. The only computation was a one-line evaluation of closed formulas (<1 s).
No MORNING_RUNS entry: no small computation is certain to close the remaining gap (§5). Directive (user, to all 15): hand over computation only when absolutely sure, with the referee's agreement, that the small computation closes the gap.
Inputs: ASM_YNORM §0–3, ASM_DTNOM §3–6, ASM_LIPSCHITZ §6, ROUTE_B_MATH Lemma A. ν = 0.04, Ω̄ = 0.3825, R = 100. r* is the NK ball radius in Ω, with r* ≤ 0.01·Ω̄ assumed where numbers are quoted.

## 1. Scaling lemma (PROVED)
For mode k, the exterior operator is L_{σ} = iσ + ∂₁ − νΔ with σ = kΩ. Every mode-k exterior quantity (Λ_k, M_k, the exterior field, its trace maps) depends on Ω only through σ. Therefore
  ∂_Ω^j Λ_k(Ω) = k^j Λ^{(j)}(σ)|_{σ=kΩ},   and the same holds for M_k.
Consequence: sup over |Ω−Ω̄| ≤ r* of any mode-k constant is a sup over σ ∈ k[Ω̄−r*, Ω̄+r*]. This fixes the powers of k in ℓ₁ (k¹) and ℓ₂ (k²) in ASM_YNORM §3. No other source of k-growth exists.

## 2. Kato bounds are uniform in Ω on all of ℝ (PROVED)
w_j = ∂_σ^j ω solves L_σ w_j = −i j w_{j−1}, w_j|_R = 0. Since Re(conj(w)·iσw) = 0, Kato's inequality gives (∂₁ − νΔ)|w_j| ≤ j|w_{j−1}| in the distributional sense. The comparison operator L₀ = ∂₁ − νΔ contains **no σ**. So every barrier bound of ASM_DTNOM §3–4 (Λ′_k ≤ 5.95e3·k at R=100 PROVED; Λ″_k formula PROVED) holds for every Ω ∈ ℝ, and in particular uniformly on the ball, with no r*-dependence.
Taylor in the ball (PROVED): ‖Λ′_k(Ω) − Λ′_k(Ω̄)‖ ≤ |Ω−Ω̄|·sup_ball‖Λ″_k‖. This is exactly the ℓ₂ structure of ASM_YNORM §3, so no extra term appears.
Consequence for H4: in ASM_YNORM, ℓ₁ and ℓ₂ are now Ω-uniform with rigorous (large) constants: ℓ₁ ≤ 5.95e3 (W³ rows, R=100). The ≈1 value stays a heuristic.

## 3. The factor R in Λ′ is a barrier artifact downstream (PROVED in a sector, local)
Downstream, the outgoing solution is transported: ω ≈ g(x₂)e^{−iσ(x₁−x₁⁰(x₂))} with x₁⁰ = √(R²−x₂²). So w₁ grows like the streamline distance s := x₁ − √(R²−x₂²), but its normal derivative at r=R does not grow.
Streamline barrier: V = kM·s on {x₁ > 0, |x₂| ≤ R sin θ₀}. Then
- ∂₁s = 1, Δs = R²/(R²−x₂²)^{3/2}, so L₀V = kM(1 − νR²/(R²−x₂²)^{3/2}) ≥ kM/2 whenever (R cos θ₀)³ ≥ 2νR², i.e. cos θ₀ ≥ (2ν/R)^{1/3} = 0.093 (θ₀ ≤ 84.7°) at R=100. [PROVED, algebra]
- ∂_r s|_{r=R} = cos θ + sin²θ/cos θ = 1/cos θ. So ∂_rV = kM/cos θ. [PROVED]
With M = 2 sup|ω̄|, this gives |∂_Ω Λ_k g| ≲ 2k/cos θ·(local sup), i.e. O(k) and not O(Rk) on |θ| ≤ θ₀. This matches the frozen symbol −ik/cos θ.
NOT closed: the sector barrier must be glued to the ASM_DTNOM barrier on the lateral boundaries |x₂| = R sin θ₀ (the comparison principle needs V ≥ |w₁| there), and the non-uniform Ŵ³ weight must be carried along s. Status: ESTIMATE for the global constant. Expected gain: ℓ₁ from 6e3 down to O(1/cos θ₀)·(weight ratio ≤ 2.83), about 30 or less.

## 4. L_ext: its Ω-dependence (NEW; value ESTIMATE, structure PROVED)
(a) The exact decay rate. The rate c₁ in Lemma A is Re(√(1+iε)−1)/(2ν) with ε = 4νΩ, which is NOT νΩ². Exact: c₁ = 5.845e-3 at Ω̄, and νΩ² = 5.852e-3, so νΩ² OVERestimates c₁ by 0.12%. K_ext = (2π)⁻¹√(ν/R)·2/c₁ = 1.0891 (not 1.088). c₁ is increasing in Ω. [evaluated closed form]
(b) Uniform on the ball: K_ext(Ω) ≤ K_ext(Ω̄−r*). This is 1.1112 at r* = 0.01Ω̄. [evaluated closed form; valid for every r* by monotonicity]
(c) **Ω-derivative (missing from ASM_LIPSCHITZ §6).** DF contains ∂_Ω E·h_Ω. With the transport form, |∂_σ v₁| ≤ C_sec·(s−R)·|v₁|, where C_sec = 1 is the transport value and is not proved globally (see §3). Differentiating F = −⟨(v₁·∇)v̄₁⟩ gives a factor 2 from the product rule. The Lemma A integral then acquires the weight (s−R), which costs one extra factor of 1/(2c₁):
  L_ext,Ω ≤ 2·C_sec·K_ext·A₁²/(2c₁) = 2·C_sec·1.111·0.016·87.3 ≈ **3.1·C_sec** (sup-u per unit |h_Ω|, on the ball).
This is **not** small. The quoted L_ext ≈ 0.02 covers only the field directions. The Ω-direction is ~150× larger, because the secular growth of ∂_Ωv₁ has to be integrated over the wake length 1/(2c₁) ≈ 85.
Remedy (PROVED bookkeeping): the Ω column appears as c_h/w_Ω, so the coefficient is 3.1·C_sec/w_Ω. Taking w_Ω ≥ 10 makes it ≤ 0.31·C_sec. The cost is a factor w_Ω on the Ω-row of A (ASM_YNORM §5). An alternative is to take R larger: L_ext,Ω ∝ R^{−1/2}A₁² ∝ R^{−3/2}.
Still open: the near-field gap at r=R (ASM_DTNOM §6). The Ω-derivative inherits it unchanged. It adds no new singularity, because (s−R) vanishes at the row.

## 5. L_mix: Ω-part (PROVED structure)
The only Ω-dependent term in the tail rows is Ω∂_s v_tail. It is bilinear, so DF(x)−DF(x̄) contributes δ_Ω∂_s h_tail + h_Ω∂_s δ_tail. For modes |k| > N, ∂_s is unbounded (factor |k|). This is bounded with coefficient 1 if and only if the tail Y-norm carries the time-derivative weight |k|⁻¹ relative to X_tail, which is the standard Oseen-resolvent pairing (GALDI_B). It is then Ω-uniform with constant exactly 1. With that choice, L_mix has no Ω-dependence beyond this unit term. C_H and β_N (ASM_LIPSCHITZ §6) remain MISSING and are Ω-independent.

## 6. Status
| item | result | status |
|---|---|---|
| Ω enters mode k only via σ=kΩ | ∂_Ω^j = k^j∂_σ^j | PROVED |
| Kato constants Λ′, Λ″ | uniform for all Ω, so r*-free | PROVED |
| Λ′ downstream sector | O(k/cos θ), no factor R | PROVED locally; global gluing ESTIMATE |
| c₁ exact | 5.845e-3 (νΩ² is 0.12% too big); K_ext = 1.089, ball 1.111 | evaluated |
| L_ext Ω-direction | ≈ 3.1·C_sec per |h_Ω|; ≤ 0.31 with w_Ω = 10 | ESTIMATE (C_sec unproved) |
| L_mix Ω-part | 1, with the |k|⁻¹ tail Y-weight | PROVED structure |
| m₁, m₂ (M_k) | Kato obstruction unchanged | MISSING |
What remains: gluing the §3 barrier (that would prove C_sec and cut ℓ₁ to O(10)); m₁ and m₂ (weighted L¹ of w₁, dispersive); the near field at r=R.
