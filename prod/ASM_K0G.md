# ASM_K0G — k=0 gradient outputs (W²|∇ω₀|, W|∇ψ₀|) of the whole-plane Oseen inverse on flux data  [asm_k0g_, round 1, awaiting referee]
Pure math. The only computation was a <1 s closed-form evaluation (mpmath: Beta function and arithmetic). No MORNING_RUNS entry.
Notation (ASM_N57/K0N/K0O/K0F): a = 1/(2ν) = 12.5, W² = (1+r)(1+d), d(z) = |z|−z₁, Φ = (2πν)⁻¹e^{az₁}K₀(a|z|), ω₀ = −∇Φ*g, u₀ = ∇^⊥ψ₀ = H*g, where H = Hess(E*Φ) (ASM_N57V §1, accepted).
Data: G := sup W²|g| (uncapped W), with g supported on |y| ≥ R (R = 0 means the whole plane).

## 0. Headline: both requested targets are FALSE, so they have no constant (the accepted results are restated here, not re-derived)
- (a) sup W²|∇ω₀| ≤ C·G is FALSE. This is ASM_N57 §3, accepted: the local Calderón–Zygmund failure, plus a wake log L that unit-scale Hölder does not cure. Differentiating ∇Φ once gives |∇²Φ| ~ 2a/(π|z|²) at 0, which is not locally integrable. So no finite constant exists, not even unweighted and not even for R > 0: the CZ failure is local.
- (b) sup W|∇ψ₀| ≤ C·G is FALSE. This is ASM_N57V §2(a), accepted. W|u| ~ √L on the wake axis, because u₂ → c > 0.
- Under the adopted R-b norms (ASM_NORM_RB) neither seminorm is in X: b₀ is dropped, and a₀ = |∇ψ₀|_{C^α_Ŵ} is exactly the seminorm that (b) blocks. The item as posed cannot be closed. What follows is the strongest true replacement I can prove, with explicit constants.

## 1. PROVED: an unweighted velocity bound sup|∇ψ₀| ≤ C_u(R)·G, with C_u explicit
Kernel (ASM_N57V, accepted): |H(z)| ≤ c₁₂/|z| + c₃e^{−ad(z)}|z|^{−1/2}, where c₁₂ = 1/(2π)+0.7278 = 0.8870 and c₃ = 1.4105.
Set f := W⁻²·1_{|y|≥R}. Then |u₀(x)| ≤ G·(c₁₂ I₁(x) + c₃ I₃(x)), where I₁ = ∫f/|x−y| and I₃ = ∫f e^{−ad}|x−y|^{−1/2}.

(1a) I₁ ≤ P₀(1+R)^{−1/4}, where P₀ = 2√π(√2π)^{1/2}B(1/4,3/2) = 26.12. [PROVED]
- Hardy–Littlewood rearrangement: 1/|x−·| is symmetric decreasing about x, so I₁ ≤ ∫f*/|y| = 2√π∫₀^∞√λ(t)dt, where λ(t) = |{f > t}|.
- Distribution bound. Put s = 1/t and c = 1+R. Using d ≥ 2rθ²/π² (T4), the set {f > t} satisfies |θ| < π√(s/(2r(1+r))) and R ≤ r < s−1. Hence λ ≤ ∫_R^{s−1}2πr√(s/(2r(1+r)))dr ≤ √2π·√s·(s−c)₊.
- Integrating: ∫√λ dt = ∫_c^∞√λ(s)s⁻²ds ≤ (√2π)^{1/2}∫_c^∞ s^{−7/4}(s−c)^{1/2}ds = (√2π)^{1/2}c^{−1/4}B(1/4,3/2). The last step substitutes s = c/u.

(1b) I₃ ≤ π²√2 + √(3π/a)·ln2 + 2πΓ(3/2)(2/a)^{3/2}/(1+R) = 13.958 + 0.602 + 0.356/(1+R), uniformly in x. [PROVED]
- Region z₁ ≤ |z|/2. Here d(z) ≥ |z|/2 and f ≤ 1/(1+R), so the contribution is ≤ (1+R)⁻¹·2π∫ρ^{1/2}e^{−aρ/2}dρ.
- Region z₁ = s > |z|/2. Here d(z) = z₂²/(|z|+z₁) ≥ z₂²/(3s) and |z|^{−1/2} ≤ s^{−1/2}. Take t = y₁ = x₁−s and slice in y₂. Let m be the slice majorant, and use (1+|y|)(1+d(y)) ≥ 1+|t|+y₂²/2 (from |y|d(y) ≥ y₂²/2; see K0F §3).
  - t ≥ 0 (0 < s ≤ x₁): ∫m dy₂ ≤ π√2(1+t)^{−1/2}, and ∫₀^{x₁}s^{−1/2}(1+x₁−s)^{−1/2}ds ≤ π. This gives π²√2.
  - t < 0: d(y) ≥ 2|t|, so sup m ≤ 1/((1+|t|)(1+2|t|)). The Gaussian mass is √(3πs/a), and ∫₀^∞dt/((1+t)(1+2t)) = ln 2. This gives √(3π/a)ln2.
- There is no log(x₁) anywhere: the upstream slices decay like t⁻², and the downstream wake integral is the Beta integral π.

Constants (ν = 0.04; closed-form evaluation <1 s):
| R | c₁₂I₁ | c₃I₃ | **C_u(R)** |
|---|---|---|---|
| 0 (whole plane) | 23.17 | 21.04 | 44.21 |
| 50 | 8.67 | 20.55 | **29.22** |
| 200 | 6.15 | 20.54 | **26.69** |
- Status: PROVED, with every step a hand bound.
- Sharpness: the exponent is sharp. No positive power of W can be put on |∇ψ₀|, because u₂ → c > 0 on the axis (N57V). The R-uniform part, about 20.5, is the Φ-block. The N57V quadrature suggests the true limit is about 4·G [ESTIMATE], so C_u is about 5–7× loose [ESTIMATE].

## 2. PROVED: this replacement fails if the data weight is capped (hat W_h convention)
If the k=0 flux row is measured in Ŵ_h² rather than W², then f ≤ Ŵ_h⁻² ~ 1/((1+r)(1+h)) upstream. Then ∫f/|x−y| ~ ∫(1/r)(1/r)r dr diverges logarithmically. Aligning the sign of g with the rows of M(∇E), whose rows have norm ~1/(2π|z|), gives |u₀(0)| = ∞.
So §1 needs the uncapped W² on the k=0 flux row. That is repair R1 of ASM_N57B, which is also required for the e-row. Ŵ_h enters §1 only through the output, which here carries no weight, so there is nothing further to transfer. This is consistent with N57B.

## 3. What the replacement means for X (design input; NOT proved here)
- a₀ = |∇ψ₀|_{C^α_Ŵ} (ASM_NORM_RB §1) is undeliverable. The candidate replacement is a₀' = sup|∇ψ₀| (weight 1), which §1 delivers with C_u.
- Lip then needs a re-check: the k=0 pair Ŵ²|ω₀||∇ψ₀| ≤ e·Ŵ·a₀' carries an extra Ŵ, so it FAILS. Under a₀' the j=0 flux term ω₀∇^⊥ψ₀ is not in Y₀.
- So a₀' alone does not close R-b either. Two options: (i) V-a moment seminorms (N57V), with symmetric-subspace invariance still unproved; or (ii) split u₀ = mean-slice (Φ-block) part + a remainder with W-weight. Both are OPEN.
- ∇ω₀: no sup-type replacement exists, for the local CZ reason. The only true statement is a log-Lipschitz/C^α modulus of ω₀, which is ASM_NORM_RB §5(iv) (the e-row Hölder constant). That is structural, its constant is MISSING, and it is not attempted here. It needs a |∇²Φ| bound with a d-shift factor, and the crude version carries e^{2a}, which is useless.

## Status
| piece | status |
|---|---|
| sup W²\|∇ω₀\| ≤ C·G | FALSE (N57 §3, accepted); no constant exists |
| sup W\|∇ψ₀\| ≤ C·G | FALSE (N57V, accepted); no constant exists |
| sup\|∇ψ₀\| ≤ C_u(R)·G, uncapped W² data | PROVED: C_u = 29.22 (R=50), 26.69 (R=200), 44.21 (R=0) |
| weight exponent 0 is sharp | PROVED (via the accepted N57V axis limit) |
| same bound with Ŵ_h² data | FALSE (log divergence), PROVED sketch §2 |
| looseness ≈ 5–7× | ESTIMATE |
| a₀' closes Lip | NO: the j=0 k=0 pair fails; OPEN |
