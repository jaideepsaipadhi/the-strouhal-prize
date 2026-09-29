# ASM_N57 — Lemma N5.7 (k = 0 inverse, div(W⁻²) ⊕ ℝ(D) → W), ν = 1/25   [asm_n57_, round 1, awaiting referee]
Pure math. The only computations were checks of a few seconds each: asm_n57_check.py, asm_n57_check2.py and asm_n57_check3.py. They produce INDICATIVE numbers only.
Notation: a = 1/(2ν) = 12.5; W² = (1+r)(1+r−x₁); d(z) = |z| − z₁ ≥ 0; Φ = (2πν)⁻¹ e^{a x₁} K₀(a|x|), which is the fundamental solution of L = ∂₁ − νΔ on ℝ².
Scope: this is the whole-plane (exterior-model) part of the lemma, i.e. B_out of ASM_K0 M4 without the cylinder. The cylinder and the mean-flow block are treated in §5.

## 1. Kernel bound [PROVED]
|∇Φ(z)| ≤ C_Φ e^{−a d(z)/2}/|z| for all z ≠ 0, with C_Φ = 4.573·a/π = 18.19.
Proof.
- ∇Φ = (a²/π) e^{a z₁}(K₀ − K₁cosθ, −K₁sinθ)(a|z|), and e^{a z₁}e^{−a|z|} = e^{−ad}.
- (i) K₁(ζ) = ζ∫₁^∞ e^{−ζt}√(t²−1) dt. Use √(t²−1) ≤ √(t−1)(√2 + √(t−1)). This gives K₁ ≤ e^{−ζ}(√(π/2ζ) + 1/ζ).
- (ii) Integrating by parts, K₁ − K₀ = ∫₁^∞ e^{−ζt}√((t−1)/(t+1)) dt. So 0 ≤ K₁ − K₀ ≤ e^{−ζ}/ζ.
- (iii) Write K₀ − K₁cosθ = (K₀ − K₁) + K₁(1−cosθ). Then use 1−cosθ = d/r ≤ min(2, √(2d/r)), |sinθ| ≤ min(1, √(2d/r)) and e^{−ad}√(ad) ≤ e^{−1/2}e^{−ad/2}. This gives
  - |∂₁Φ| ≤ (a/πr)(3 + √(π/e))e^{−ad/2},
  - |∂₂Φ| ≤ (a/πr)(1 + √(π/e))e^{−ad/2}.
- Combining the two components in quadrature gives the constant 4.573. ∎
Grid check (asm_n57_check3): the largest ratio of the true kernel to this bound is 0.291, so the bound is about 3.4× loose.

## 2. ω-part of N5.7, whole plane [PROVED modulo the constant C_I]
For f = ∇·g with G := sup W²|g| < ∞, set ω = −∇Φ * g. This is the unique solution of Lω = f with ω → 0. Then
  sup W|ω| ≤ C_Φ · C_I · G,  where  C_I := sup_x W(x) ∫ e^{−a d(x−y)/2} |x−y|⁻¹ W(y)⁻² dy.
- Why C_I < ∞ [PROVED as scaling, constant not rigorous]: use parabolic slicing at x = (L, 0), with s = L − y₁ and t = y₁.
  - Two ingredients: the kernel has L¹ mass ~ s^{−1/2} per slice and width √(s/β), with β = a/2; the data slice has ∫W⁻²dy₂ ≤ c·t^{−1/2} and sup ≤ 1/(1+t).
  - Use the sup bound when the kernel is narrower than the data, and the mass bound otherwise. Every region then gives O(L^{−1/2}), with at most a log(β/2) factor, and W(x) ~ L^{1/2}.
  - Off the wake and upstream, W(x) grows like |x|, but the kernel is exponentially small outside the backward paraboloid, which gives O(|x|^{−1/2}).
  - This is the rigorous form of the §9.2 heat model. The ∂₁g₁ part is included because the bound uses |∇Φ| in full.
- C_I ≈ 5.29 [INDICATIVE]. Refined polar quadrature (asm_n57_check2) on the wake axis gives 2.18, 3.54, 4.54, 5.02, 5.20, 5.27, 5.29 at L = 1, …, 10⁶. The increments shrink like L^{−1/2}. Off-axis and upstream values are smaller, at most 2.6 (asm_n57_check).
- **Result:** sup W|ω₀| ≤ 96·G. Here C_Φ is rigorous and C_I is INDICATIVE. With the grid-sharp kernel constant the bound is about 28·G (INDICATIVE).
- ℝ(D) direction: with a fixed smooth mass profile m (∫m = 1), the response is Φ*m. On the wake axis WΦ → (4πν)^{−1/2} = 1.41, so it is bounded [INDICATIVE]. The response to div(W⁻²) data carries no mass, which agrees with §9.2.

## 3. NEGATIVE RESULT: the W²|∇ω₀| target of N5.7 is FALSE for sup-type flux data [PROVED at the level of standard asymptotics]
The target (W|ω₀|, W²|∇ω₀|, W|∇ψ₀|) cannot be met in its second component. There are two separate obstructions.
- (a) Local obstruction. ∇ω = −∇²Φ * g, and ∇²Φ is a Calderón–Zygmund kernel. It differs from the Laplace kernel by an integrable remainder near 0. So sup|∇ω| is not controlled by sup|g|; the classical counterexample is g = sign(x₁x₂)χ. This can be repaired with a local Hölder norm on g.
- (b) Large-scale obstruction, which unit-scale Hölder does NOT repair.
  - In the wake, ∂_yω ≈ ∫ds ∫ ∂²_yG(s, y − y′) g(L−s, y′) dy′, where G is the heat kernel of ν∂²_y and ‖∂²_yG(s)‖_{L¹} = c/(νs).
  - Choose g(L−s, ·) = L⁻¹·sign ∂²_yG(s, ·), smoothed at scale √s, for s ∈ (1, L/2). This g satisfies |g| ≤ C W⁻² and is smooth on scales ≥ 1.
  - Its response is W²|∂_yω(L,0)| ≳ (c/ν)·log L → ∞. The Oseen-minus-heat corrections are integrable (O(s^{−3/2}) relative), so they do not cancel this.
  - This is the failure of L^∞ maximal regularity for the heat equation, appearing on the wake scale.
- Consequence: no finite ‖A‖_{Y→X} can exist with the current X (b₀ = sup W²|∇ω₀|) and Y₀ = sup W²|g| ⊕ ℝ. So the NK closing inequality of ASM_THEOREM §10.4 cannot be met in these norms.
- Repair options. These are design decisions for the referee and asm_thm_, not proved here.
  - R-a: put Y₀ in a weighted **parabolic-scale Hölder** norm: sup W²|g| + sup W²·ℓ(x)^α[g]_{α, B(x, ℓ(x))}, with ℓ ~ min(|x|, √(1+|x|)) in the wake. Schauder theory is scale-invariant, so W²|∇ω₀| then holds. The constant is MISSING.
  - R-b: remove b₀ from X. Keep e = W|ω₀| (§2 delivers it) and handle the k ≠ 0 row term ∇^⊥ψ_k·∇ω₀ = ∇·(ω₀∇^⊥ψ_k) in flux form. But the k ≠ 0 X also contains ∇ω_k, so the same CZ issue (a) recurs there locally. R-b therefore also needs local Hölder. It avoids (b) only because the k ≠ 0 kernels decay exponentially.
  - Either way, Lemma P (ASM_THEOREM §10.1) and Lip ≤ 1 (§10.3) must be re-derived in the chosen norms. Under R-b, e is primary and b₀ disappears. §10.3 used b only through a_h b_k in the k ≠ 0 rows, so a flux-form k ≠ 0 Y component would be needed.

## 4. W|∇ψ₀| [INDICATIVE only]
Biot–Savart from W|ω₀| alone diverges logarithmically (C_BS = ∞, as already noted in the log). Use instead the Oseen velocity kernel acting on g: u = ∇E * g. Its bound has a wake part e^{−βd}/|z| and a potential part (1+|z|)⁻², with a log singularity at 0.
Scaling gives W|u| = O(1) everywhere. Examples: at the lateral point (0, L), L·L⁻²·(mass of W⁻² in B_L ~ √L) → 0; on the wake axis it is O(1). The explicit constant is MISSING, and it needs explicit Oseen-tensor bounds of the same kind as §1.

## 5. What N5.7 still needs (in order)
1. A norm decision between R-a and R-b (§3). Without it N5.7 is false as stated. This is the top item.
2. A rigorous bound on C_I: a hand-bound version of §2's slicing with explicit constants, or an interval-arithmetic quadrature. The latter qualifies for MORNING_RUNS only once the §3 norm is fixed; it is not proposed now.
3. The explicit constant for §4 (the velocity kernel).
4. The cylinder. Couple this whole-plane operator to b̃_in via the ASM_K0 (K0-inv) split. The no-slip boundary correction (a boundary layer plus the D row) is MISSING.
5. The mean-flow block (ū − e₁)·∇ as a perturbation. A Neumann series needs sup W|ū−e₁|·(the §2/§3 constants) < 1, which has not been checked.

## Status
| piece | status |
|---|---|
| kernel bound, C_Φ = 18.19 | PROVED |
| sup W\|ω₀\| ≤ C_Φ C_I G, C_I < ∞ | PROVED (structure); C_I ≈ 5.29 INDICATIVE, so ≈ 96 (≈ 28 grid-sharp) |
| W²\|∇ω₀\| from div(W⁻²) | FALSE (log L); norm redesign needed |
| W\|∇ψ₀\|, cylinder, mean-flow block | MISSING (bounded by scaling, INDICATIVE) |
No MORNING_RUNS entry: no computation is certain to close a gap until the §3 norm is decided (standing directive).
