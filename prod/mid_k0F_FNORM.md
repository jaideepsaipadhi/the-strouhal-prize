# mid_k0F_FNORM — the k≠0 X norm controls F = sup W³|∇·g| (item mid-k0-Fnorm, prefix mid_k0F_)
This is pure math. The only computations were float evaluations of the closed-form hand bounds below, taking a few seconds: mid_k0F_consts.py and mid_k0F_sanity.py. There is no MORNING_RUNS entry.
Notation follows ASM_N57/K0N and mid_k0grad_GRADOUT: ν = 0.04, a = 1/(2ν) = 12.5, Ω = 0.38249, W² = (1+r)(1+d), d(z) = |z| − z₁.
Scope: the whole-plane kernel, the same scope as K0N/K0F/GRADOUT. There is no cylinder or DtN correction.

## 0. What is needed
GRADOUT gives sup W²|∇ω₀| ≤ K_F·F + (K_B+J_N)·G, with F = sup W³|∇·g| and g = v̄₁ω_h + hω̄₁ (+ the conjugate pair).
Both v̄₁ = ∇^⊥ψ̄₁ and h = ∇^⊥ψ_h are divergence-free, so
  ∇·g = Σ_{j=±1} ( v̄_j·∇ω_{h,−j} + h_j·∇ω̄_{−j} ).

## 1. Lemma 1 (algebra; exact weight match under the §8.4 uncapped weights) [PROVED]
The k≠0 X of ASM_THEOREM §8.4/§9.1 contains a = Σρ^{|k|} sup W|∇ψ_k| and b = Σρ^{|k|} sup W²|∇ω_k|, with ρ = 1. Pointwise, W³|v̄·∇ω_h| ≤ (W|v̄|)(W²|∇ω_h|). Hence, on r ≥ R,
  **F ≤ 2( ā₁·b(h) + a(h)·b̄₁ ) ≤ 2 max(ā₁, b̄₁)·‖h‖_X**,
where ā₁ = sup_{r≥R} W|v̄₁| and b̄₁ = sup_{r≥R} W²|∇ω̄₁| are orbit numbers (MISSING: forward team).
F is therefore controlled by the k≠0 X norm, provided that X really contains W²|∇ω_k|. That is the content of §2: the k = ±1 inverse must deliver this seminorm.

## 2. Lemma 2 (k≠0 resolvent, weighted gradient output) [PROVED as a hand bound; its sup is float-evaluated]
Let L_k ω = ∂₁ω + iκω − νΔω = f on ℝ², with κ = kΩ ≠ 0 and ω → 0. Then:
- Fundamental solution: Φ_k(z) = (2πν)⁻¹ e^{a z₁} K₀(β|z|), β² = a² + iκ/ν. The proof is the substitution ω = e^{az₁}φ, with a − νa² = νa².
- The gradient is ∇Φ_k = (2πν)⁻¹e^{az₁}[a K₀ e₁ − βK₁ ẑ].
- k = 1: β = 12.505845 + 0.382311i. The decay rate is δ := Re β − a = 5.845e-3, a decay length of 171. κ' := |β − a| = 0.38236.
- k = 2: δ = 2.33e-2.

(i) Bessel bounds [PROVED]. Use K_m(ζ) = ∫₀^∞ e^{−ζ cosh u}cosh(mu)du. For Re ζ > 0 this gives |K_m(ζ)| ≤ K_m(Re ζ). Also K₁ − K₀ = ∫e^{−ζcosh u}(cosh u − 1)du has a nonnegative integrand, so |K₁−K₀|(ζ) ≤ (K₁−K₀)(Re ζ). Substituting cosh u = 1+v, for t > 0:
  K₀(t) ≤ √(π/2t)e^{−t},  (K₁−K₀)(t) ≤ √(π/2t)e^{−t}/(2t),  K₁(t) ≤ √(π/2t)e^{−t}(1+1/(2t)).

(ii) Pointwise kernel bound [PROVED]. Split ∂₁ as
  aK₀ − βcosθK₁ = a cosθ(K₀−K₁) + a(1−cosθ)K₀ + (a−β)cosθK₁,
and use |sinθ| ≤ √(2d/ρ). With t = bρ and b = Re β:
  2πν|∇Φ_k| ≤ e^{−ad−δρ}√(π/2bρ)·[a/(2bρ) + a d/ρ + κ'(1+1/2bρ) + |β|√(2d/ρ)(1+1/2bρ)].
Splitting in this way avoids the false O(a) size of ∂₁Φ. Only κ' ≈ κ remains, and that part is genuine: it comes from the phase e^{−iκt}.

(iii) Angular integrals [PROVED]: ∫₀^{2π}e^{−ad}d^p dθ ≤ min(2π(2ρ)^p, Γ(p+½)(π²/4a)^p·π/√(2aρ)). The proof uses 2θ²/π² ≤ 1−cosθ ≤ θ²/2.

(iv) Weight splitting [PROVED]. Write x = y + z and L = |x|.
- In every case (1+d(x)) ≤ (1+d(y))(1+d(z)), by subadditivity. So (1+d(x))(1+d(y))^{−3/2} ≤ 1+d(z).
- Region B, |y| ≥ L/2: (1+|x|)(1+|y|)^{−3/2} ≤ m(L,ρ) := (1+L)·max(1+L/2, 1+ρ−L)^{−3/2}.
- Region A, |y| < L/2: |z| ≥ L/2, and the ratio is ≤ (1+L)(1+d(z))(1+|y|)^{−3/2}(1+d(y))^{−1/2}.
- Global (for small L): the ratio is ≤ (1+L)(1+max(0,ρ−L))^{−3/2}(1+d(z)).
This gives
  W(x)²|∇ω(x)| ≤ sup W³|f| · min{ U(L), B(L) + A(L) },
with the following pieces:
- B(L) = ∫₀^∞ P(ρ)m(L,ρ)dρ, where P(ρ) := ∫_{|z|=ρ}|∇Φ_k|(1+d) ds, bounded via (ii) and (iii) (P_hand).
- A(L) = (1+L)·S(L/2)·N(L/2), where S(ℓ) = sup_{|z|≥ℓ}|∇Φ_k|(1+d). For fixed d the bound (ii) is decreasing in ρ, so ρ = ℓ can be used.
- N(ℓ) = ∫_{|y|≤ℓ}(1+|y|)^{−3/2}(1+d)^{−1/2} ≤ 2π∫₀^ℓ r(1+r)^{−3/2}min(1, asinh√(2r)/√(2r))dr.
- U(L) = ∫P(ρ)(1+L)(1+max(0,ρ−L))^{−3/2}dρ.
Brackets on L-intervals [L₀, L₁] are rigorous by monotonicity: (1+L) ≤ (1+L₁), S(L/2) ≤ S(L₀/2), N(L/2) ≤ N(L₁/2), and m ≤ its (L₀, L₁) version.

(v) Numbers (float quadrature, NOT interval; k = 1):
- **C_grad(k=±1) := sup_x W²|∇ω|/sup W³|f| ≤ 467** over L < 6e4. The worst bracket is L ≈ 205–240, i.e. about one decay length 1/δ downstream.
- Tail L > 6e4: B ≤ 2^{3/2}M₁/√(1+L) ≤ 3.9, with M₁ = ∫P ≤ 340 (hand). A ≤ 1e-72 there.
- The ρ-integrals are truncated at 2.5e4. The tail factor is e^{−δ·2.5e4} = e^{−146}.
- The S(ℓ) max over d is taken on a grid (float).
- Sanity check (exact complex kve kernel): P_hand/P_true = 6.2, 3.7, 3.3, 3.1, 2.7, 2.2, 2.0 at ρ = 0.05 … 3000, so the bound always lies above the true value. M₁(true) ≈ 110 vs 340 (hand). The true C_grad is therefore likely about 150 [ESTIMATED].
- k = −1 is the complex conjugate and has the same bound. |k| ≥ 2 has larger δ, so its constants are smaller (not tabulated).
- Why δ is the right scale: on unweighted L^∞, the operator norm equals ∫|Φ_k| ≈ 1/δ ≈ 171. Absolute-kernel bounds cannot see the e^{−iκt} phase, and sup norms are dual to L¹. So the size of C_grad is intrinsic to the sup-type X/Y, not an artefact of the proof.

## 3. Result
The loop closes under the §8.4 uncapped k≠0 weights:
  pointwise k≠0 data W³|f_k| —(Lemma 2, 467)→ W²|∇ω_{±1}| ∈ X —(Lemma 1)→ F ≤ 2max(ā₁,b̄₁)‖h‖_X —(GRADOUT, 650)→ W²|∇ω₀|.
The loop is consistent because the k≠0 rows keep POINTWISE data. The term ∇^⊥ψ_m·∇ω₀ is pointwise W³ by W⁻¹·W⁻², and W²|∇ω₀| is supplied by GRADOUT.
Composite coefficient on ‖h‖_X in sup W²|∇ω₀| from this coupling: 650·2max(ā₁,b̄₁) = 1300·max(ā₁,b̄₁) at R = 200 (whole plane). This is not small unless ā₁ and b̄₁ ≪ 1e-3. So it belongs inside A (the exterior rows), not in Z₀. This agrees with the ASM_K0N §6 recommendation.

## 4. Under R-b (ASM_NORM_RB, Ŵ = Ŵ_h, V = (1+r)^σ) [PROVED]
b and a₁ carry Ŵ²V. We have W³ ≤ 2^{3/2}(1+r)³ and Ŵ⁴V² ≥ (1+r)^{2+2σ}, so
  F ≤ 2·2^{3/2}·sup(1+r)^{1−2σ}·(ā₁b + a₁b̄)   (with ā₁, b̄ now the Ŵ²V-weighted orbit numbers).
This is finite if and only if σ ≥ ½, as a norm bound. Upstream W³/(Ŵ⁴V²) ~ r^{1−2σ} is sharp, because Ŵ² → (1+r)(1+tanh 1·…) is bounded by 2(1+r).
At the recommended σ = ¼ the X norm does NOT control F. This is a failure of the norm inequality, not a proof that the coupling is unbounded. In addition, R-b drops b₀, so GRADOUT's W²|∇ω₀| output is unused there.
Also, R-b's k≠0 flux data G_k produce ∇ω_k only through ∇²Φ_k, a CZ kernel, so the gradient output needs the local Hölder part. Lemma 2 covers the pointwise part only.

## 5. R-a (parabolic Hölder Y₀) is not an alternative that avoids §2
R-a needs [g]_α of g = v̄₁ω_h + hω̄₁. That requires a Hölder (or gradient) seminorm of ω_h at k = ±1, which is again an output of the k≠0 resolvent through the same kernel ∇Φ_k. Lemma 2 (with |x−x'|^{1−α}-interpolation) supplies it with the same δ⁻¹-scale constants. So R-a costs at least as much as the direct route. It was not pursued further.

## Status
- PROVED: Lemma 1 (F ≤ 2max(ā₁,b̄₁)‖h‖_X under §8.4 weights). Lemma 2 structure: the Bessel bounds, the kernel split, the angular bounds and the weight splitting. §4: the σ ≥ ½ condition under R-b.
- FLOAT (not interval): C_grad(±1) ≤ 467 and M₁ ≤ 340. Sanity: the hand bound is 2–6× above the exact kernel.
- ESTIMATED: true C_grad ≈ 150.
- MISSING:
  - the orbit numbers ā₁ and b̄₁ (forward team);
  - cylinder/DtN corrections (whole plane only, as K0N/K0F/GRADOUT);
  - interval evaluation of the 1-D integrals;
  - the Hölder part for R-b flux data;
  - the norm decision (§8.4 uncapped vs R-b with σ ≥ ½), which is asm_'s call.
- WARNING: C_grad ≈ 467, with a true value of about 150, enters ‖A‖. Against ‖A‖ ~ 75 (INDICATIVE) this is a budget concern.
