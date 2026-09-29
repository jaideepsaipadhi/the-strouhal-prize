# mid_k0Fx_EXTERIOR — cylinder/DtN (Green) correction for the k≠0 weighted gradient output on r ≥ R
Item: mid-k0F-exterior (prefix mid_k0Fx_). This addresses caveat C3 of mid-k0-Fnorm (whole-plane Lemma 2 only).
Notation is as in mid_k0F_FNORM: ν=0.04, a=1/(2ν)=12.5, Ω=0.38249, κ=kΩ, β²=a²+iκ/ν, b=Reβ, δ=b−a, κ'=|β−a|, W²=(1+r)(1+d), d(z)=|z|−z₁.
Φ_k(z)=(2πν)⁻¹e^{az₁}K₀(β|z|) solves L_kΦ=δ₀, where L_k=∂₁+iκ−νΔ.

## 1. Setting and hypothesis (H)
Let R_b := R−1. Assume ω ∈ C²({r ≥ R_b}) solves L_kω = f on {r > R_b}, with k ≠ 0 and ω, ∇ω of at most polynomial growth.
In Route B, the exterior field on r ≥ R and the interior certificate field on the annulus R_b ≤ r ≤ R are one solution: the overlap annulus lies inside the certificate domain, and f there is the interior forcing.
Data norms:
- F' := sup_{r>R_b} W³|f|
- D0 := sup_{r=R_b} W²|ω|
- D1 := sup_{r=R_b} W²|∂_rω|
D0 and D1 are traces of rows already present in X (W²|ω|, W²|∇ω| on the certificate annulus).

## 2. Green representation [PROVED]
Take n outward from Ω={r>R_b}, i.e. n = −ŷ. Integrating Φ(x−y)Lω(y) by parts on Ω∩{r<ρ∞} gives, for x ∈ Ω,
  ω(x) = ∫_Ω Φ(x−y)f(y)dy − ∫_{r=R_b}[ n₁Φ(x−y)ω − νΦ(x−y)∂_nω + νω ∂_{n_y}Φ(x−y) ] ds_y.
- The step uses −∂_{y₁}Φ(x−y)+iκΦ−νΔ_yΦ = δ_x.
- The circle at ρ∞ drops out because |Φ|,|∇Φ| ≤ C e^{−δρ}ρ^{−1/2} with δ>0 (k≠0), while ω and ∇ω grow at most polynomially.
Differentiating in x for |x| ≥ R, where |x−y| ≥ 1 so there is no singularity:
  ∇ω(x) = ∇(Φ*f1_Ω)(x) − ∫[ n₁∇Φ(z)ω − ν∇Φ(z)∂_nω − νω∇²Φ(z)n ] ds_y,  z = x−y.

## 3. Kernel bounds [PROVED; hand bounds]
- |∇Φ|: the cancellation split (ii) of mid_k0F_FNORM:
  2πν|∇Φ| ≤ g₁ := a(K₁−K₀)+a(d/ρ)K₀+κ'K₁+|β|√(2d/ρ)K₁.
- |∇²Φ| (new): ∇²[e^{az₁}K₀(βρ)] = e^{az₁}[ (ae₁−βẑ)⊗(ae₁−βẑ)K₀ + aβ(K₀−K₁)(e₁⊗ẑ+ẑ⊗e₁) + (β/ρ)K₁(2ẑ⊗ẑ−I) ].
  This uses ∇²K₀(βρ) = β²K₀ẑẑ + (β/ρ)K₁(2ẑẑ−I), so the O(a²) terms cancel into the square. |ae₁−βẑ| ≤ κ' + a√(2d/ρ). Hence
  2πν|∇²Φ| ≤ g₂ := (κ'+a√(2d/ρ))²K₀ + 2a|β|(K₁−K₀) + (2|β|/ρ)K₁.
- In both, K_m means K_m(bρ) times e^{az₁}, i.e. the bounds (i) of FNORM with e^{az₁−bρ} = e^{−ad−δρ}. Here t = bρ ≥ 12.5.

## 4. Weight transfer [PROVED]
Use |y| = R_b (so 1+|y| = R), 1+|x| ≤ R+|z|, and 1+d(x) ≤ (1+d(y))(1+d(z)) (subadditivity of d). Then
  W²(x) ≤ W²(y)·Γ(z),  Γ(z) := (1+|z|/R)(1+d(z)).

## 5. Theorem (exterior k≠0 gradient output)
For |x| ≥ R:
  **sup_{r≥R} W²|∇ω_k| ≤ C_grad(k)·F' + T_A(k,R)·D0 + ν·T_B(k,R)·D1**,
where C_grad is the whole-plane Lemma 2 constant of FNORM, applied to f1_{r>R_b}, and
  T_A := sup_{|x|≥R} ∫_{|y|=R_b} Γ(z)(g₁+νg₂)/(2πν) ds_y,  T_B := sup_{|x|≥R} ∫ Γ g₁/(2πν) ds_y.
- The |n₁| ≤ 1 term plus the double layer give the g₁+νg₂ integrand.
- The single layer carries ν|∂_nω|.
- The theorem is PROVED given the constants. The constants are float-evaluated (below).

## 6. Numbers [FLOAT, not interval]
Script: mid_k0Fx_consts.py (global x-grid), mid_k0Fx_refine.py (refinement near the argmax, NY = 4e4 vs 8e4, which agree to 1e-6).

| k | R | T_A | T_B | νT_B | argmax |
|---|---|---|---|---|---|
| 1 | 200 | 19.89 | 17.01 | 0.680 | |x| = R, θ ≈ 1.395 |
| 2 | 200 | 18.40 | 15.65 | 0.626 | coarse grid |
| 1 | 100 | 19.41 | 16.35 | 0.654 | θ ≈ 1.335 |

At R = 200, k = ±1:
  sup_{r≥R} W²|∇ω_{±1}| ≤ 467·F' + 19.9·D0 + 0.68·D1   (float).
- The maximiser sits on the wall, near θ ≈ 80°. There the circle is nearly tangent to the flow, so the upstream arc feeds x along a long near-wake window.
- The far wake is not the maximiser: the Γ factor (1+|z|/R) is harmless at R = 200.
- T_A, T_B are essentially R-independent (19.4 → 19.9 from R=100 to 200). So the correction does NOT decay with R, but it is O(20), which is small next to C_grad = 467.

## 7. Status
- PROVED: the representation (§2), the Hessian kernel bound (§3), the weight transfer (§4), and the theorem structure (§5) under (H).
- FLOAT (not rigorous): T_A, T_B. They are sampled sups on an x-grid with refinement, plus Riemann sums over the circle. The integrand is smooth because |z| ≥ 1, so the quadrature has converged (1e-6). The sup over x is sampled. A rigorous version needs interval evaluation with Lipschitz-in-x brackets. Not done.
- The budget should use a safety-rounded T_A ≤ 20.5 and νT_B ≤ 0.70 until intervals replace them.
- DEPENDENCIES:
  - (H) requires the certificate annulus to reach r = R−1, and D1 requires the interior X to contain W²|∇ω_k| (ROUTE_B_RESIDUAL "add sup W²|∇ω| to X").
  - If the interior certificate ends exactly at r = R with no overlap, use the variant with the circle at R. The same theorem and constants then hold for r ≥ R+1, but the strip R ≤ r < R+1 needs a boundary-Schauder estimate, which is NOT provided. There the double layer grows like 1/dist.
- Not addressed: interval arithmetic; the tabulation for |k| ≥ 3 (k = 2 is already smaller); the C_grad rigor (FNORM C1); the orbit numbers.
- No MORNING_RUNS entry: the rigorous upgrade is interval arithmetic, and I am not certain that a short script closes it without a Lipschitz-bracket design.
