# ASM_A1LW — can a₁ carry Ŵ²V(1+ℓ)? (asm-a1-logweight, prefix asm_a1lw_, round 1, awaiting referee)
Pure math. The only computation was under 1 s of arithmetic on the closed-form constant in §3. No MORNING_RUNS entry.
Setting: ASM_NORM_RB (R-b) with option (b) of ASM_RBWB: e_L = |ω₀|_{C^α_{Ŵ_L}}, where Ŵ_L = Ŵ/(1+ℓ) and ℓ = ln(1+ρ/R). Ŵ is capped (h = 1), so √(1+r) ≤ Ŵ ≤ √(2(1+r)): Ŵ is ISOTROPIC up to a factor √2. V = (1+r)^σ with 0 < σ < 1. Target: a₁^L := Σ_{j≠0} ρ^{|j|}|∇ψ_j|_{C^α_{Ŵ²V(1+ℓ)}}. This closes the l=0 row Ŵ³V|ω₀∇ψ_m| ≤ e_L·a₁^L.

## 0. Summary
- PROVED: the FLUX part of Y1 maps into a₁^L. The gain is a full Ŵ ~ r^{1/2} over what a₁ needs, and it absorbs the log twice over. The mechanism is not only the exponential decay of Φ_k. The velocity kernel ∇^⊥Δ^{-1} is algebraic (|z|^{-1}), so exponential decay does not reach u. What does the work is that flux data make ω an exact divergence, ω = ∇·H, which turns Biot–Savart into a Calderón–Zygmund kernel |z|^{-2}.
- PROVED NEGATIVE (this is new, and it is independent of option (b)): the POINTWISE part f of Y1 (weight Ŵ³V) does NOT map into a₁, even in the unlogged weight Ŵ²V. The loss is a full r^{1/2}. So NORM_RB §5(i) ("the pointwise and flux parts give d… and a₁") and §5(ii) ("σ > 0 and Γ_j = 0 give |∇ψ_j| ≲ r^{-1-σ}") are false as stated for pointwise data. Under the current R-b, the j=0, (j,l≠0) and Ω monomials that are booked as pointwise f_m are therefore unsupported.
- PROVED (repair): every monomial of the m≠0 rows can be written in flux form ∇·G or curl form ∇^⊥·F. With the Y1 redesign of §4, all rows close with a₁^L, and the target l=0 row closes with coefficient 1.

## 1. Negative: pointwise f does not give a₁ [PROVED]
Let f = χ(r)cosθ(1+r)^{-β} with β = 3/2+σ, where χ is a smooth cutoff to r ≥ 2. By the isotropy of Ŵ, |f|_{C^α_{Ŵ³V}} < ∞. Also ∫f = 0, and f is admissible under Fix(S) after (anti)symmetrisation in x₂.
At harmonic k ≠ 0, ω_k solves (ikΩ + ∂₁ − νΔ)ω = f, so ω = Φ_k*f = f/(ikΩ) + O(r^{-β-1}). Every term in the error carries at least one derivative of f, and the kernel decays exponentially.
Next, Δψ = −ω. Since Δ(r^{2−β}cosθ) = ((2−β)²−1)r^{-β}cosθ and (2−β)² ≠ 1 (β = 3/2+σ ∈ (3/2, 5/2) \ {3}), we get ψ = c·r^{2−β}cosθ + (harmonic, decaying) + lower order, with c ≠ 0. The exterior no-slip correction only adds r^{-1}cosθ-type and exponentially localised terms, and these cannot cancel r^{1/2−σ}.
Hence |∇ψ_k| ~ r^{1−β} = r^{−1/2−σ}, and sup Ŵ²V|∇ψ_k| ~ r^{1/2} = ∞.
The general rule: |ω| ≲ r^{-β} with β < 2 gives |u| ~ r^{1−β} generically. The near-field Biot–Savart integral ∫_{|z|<r/2}|z|^{-1}r^{-β} dz ~ r^{1−β} is attained. Γ = 0 removes only the r^{-1} monopole, not this near-field mass.

## 2. Positive: flux data give a₁^L [PROVED structurally; constants MISSING as in NORM_RB §5(i)]
Data: g = ∇·G with |G|_{C^α_{Ŵ³V}} ≤ 1, at harmonic k ≠ 0, in the whole plane (the cylinder is treated in §2(d)).
(a) H := Φ_k*G (componentwise) and ω = ∇·H = ∇Φ_k*G. We have Ŵ(x) ≤ √2·Ŵ(y)Ŵ(x−y) and V(x) ≤ V(y)V(x−y) (NORM_RB §5(i)). Φ_k and ∇Φ_k are exponentially decaying, with |Φ_k| ~ log|z| and |∇Φ_k| ~ |z|^{-1} at 0, so both are integrable against Ŵ³V. Hence
   sup Ŵ³V|H| ≤ C_H := 2^{3/2}∫|Φ_k|Ŵ³V,   sup Ŵ³V|ω| ≤ C_ω := 2^{3/2}∫|∇Φ_k|Ŵ³V   (the second is the d-delivery).
   Using Ŵ³V ≥ (1+r)^β with β = 3/2+σ: |H|, |ω| ≤ C·(1+|y|)^{-β}.
(b) Biot–Savart with the divergence moved onto the kernel. Let K = ∇^⊥E, E = −(2π)^{-1}ln|z|, so |K| = (2π|z|)^{-1} and |∇K| ≤ (π|z|²)^{-1}. Fix x with |x| = ρ and split y ∈ B₁ := {|x−y| < 1}, B₂ := {1 ≤ |x−y| < (1+ρ)/2}, B₃ := the rest.
   - B₁: ∫|K||ω| ≤ C_ω(1+ρ/2)^{-β}·1 (because (1+|y|) ≥ (1+ρ)/2 there).
   - B₂: integrate ∫K·(∇·H) by parts, u = ∫∇K·H + (boundary terms on |z| = 1 and |z| = (1+ρ)/2). Each sphere term is ≤ |K|·|H|·(length) ≤ C_H(1+ρ)^{-β}·O(1). The volume term is ≤ π^{-1}C_H 2^β(1+ρ)^{-β}∫_{1<|z|<(1+ρ)/2}|z|^{-2}dz = 2^{β+1}C_H(1+ρ)^{-β}ln((1+ρ)/2).
   - B₃: after the same integration by parts, ∫_{|z|≥(1+ρ)/2}|∇K||H| ≤ C_H[(4/π)(1+ρ)^{-2}∫_{|y|≤2ρ}(1+|y|)^{-β}dy + ∫_{|y|>2ρ}…] = O((1+ρ)^{-β}), because β < 2.
   Total: |u(x)| ≤ C_u(1+ln(1+ρ))(1+ρ)^{-β}, where C_u is explicit in C_H and C_ω.
   The Hölder part: ∇u = (∇∇^⊥Δ^{-1})ω is a CZ operator applied to ω. It has the same three-region bound, with ω ∈ C^α locally on B₁ (d carries [Ŵ³Vω]_α). So [Ŵ²V(1+ℓ)u]_α is bounded by sup|∇u| times the weight and the weight-Lipschitz factor, exactly as for L_q in NORM_RB §4.
(c) Log absorption. Ŵ²V(1+ℓ)|u| ≤ 2(1+ρ)^{1+σ}(1+ℓ)·C_u(1+ln(1+ρ))(1+ρ)^{-3/2-σ} = 2C_u·(1+ℓ)(1+ln(1+ρ))/√(1+ρ). With ℓ ≤ ln(1+ρ), sup_t (1+ln t)² t^{-1/2} = 16e^{-3/2} = 3.570, attained at ln t = 3. So
   **sup Ŵ²V(1+ℓ)|∇ψ_k| ≤ 7.14·C_u·|G|_{C^α_{Ŵ³V}}**, uniformly in R. On ρ ≥ R, the exact factor 2(1+ℓ)(1+ln(1+ρ))/√(1+ρ) is ≤ 2.35 (R = 50) and ≤ 1.50 (R = 200).
   The spare margin is r^{1/2}/log² r → ∞. So any weight Ŵ²V·λ(ρ) with λ = o(√ρ/ln ρ) is also delivered. The log is not tight.
(d) Cylinder. The exterior solution is the whole-plane particular solution plus a homogeneous no-slip correction. At k ≠ 0 the correction vorticity decays exponentially in every direction (same rate as NORM_RB §5(i)). Γ_k = 0 (NORM_RB §5(ii)) and zero flux through r = 1 hold, so its velocity is O(r^{-2}) (dipole). Since σ < 1, r^{-2}·r^{1+σ}·(1+ℓ) → 0: bounded. The constant is MISSING, and it is of the same type as K0CYL's C_D.
(e) |j| weight (needed in §4). At harmonic k, ω = (ikΩ)^{-1}(g − ∂₁ω + νΔω), and for flux or curl data the velocity part of (ikΩ)^{-1}g is order-0 CZ. So |k|·|u_k| is bounded by the data without a growing constant: the symbol |k|/|ikΩ + iξ₁ + ν|ξ|²| ≤ 1/Ω. So a₁^L may carry Σ|j|ρ^{|j|} like d. PROVED at the symbol level. The weighted constant uses the same (a)–(c) argument.

## 3. Curl-form data [PROVED structurally]
Data: g = ∇^⊥·F with |F|_{C^α_{Ŵ²V(1+ℓ)}} ≤ 1 AND |g|_{C^α_{Ŵ³V}} ≤ 1. In the whole plane, curl commutes with the constant-coefficient resolvent, so u = L_u^{-1}F + ∇p-type term. L_u is the componentwise Φ_k-convolution, and the gradient part is the Leray projection, an order-0 CZ operator. The weight Ŵ²V(1+ℓ) is submultiplicative up to a bounded factor: 1+ℓ(x) ≤ (1+ℓ(y))(1+ln(1+|x−y|/R)), and the exponential kernel absorbs ln(1+|z|/R). Leray is bounded on the power weight (1+r)^{1+σ} (1+σ < 2) up to the same log, and the log is absorbed only if F has one power of Ŵ to spare. It does NOT have that spare power. So:
   - The Φ_k-convolution part is PROVED.
   - The Leray part: in 2D, u = ∇^⊥Δ^{-1}ω exactly, with ω = Φ_k*g, and g is in Ŵ³V. Apply §2(b) with H := Φ_k*(F^⊥-rotated), so that ω = ∇·H and |H| ≲ Ŵ^{-2}V^{-1}(1+ℓ)^{-1}. This gives |u| ≲ (1+ln ρ)ρ^{-1-σ}(1+ℓ)^{-1}. That is short by exactly one log ln ρ against Ŵ²V(1+ℓ).
   So curl-form data close only with a₁ in the unlogged weight. The CZ log costs exactly what option (b) tries to gain. A sharper CZ bound (angular cancellation, as in ASM_Y0R) would remove it. That bound is OPEN.

## 4. Consequence for the m ≠ 0 rows (repair of NORM_RB §4)
Rewrite every monomial in divergence form, J(ψ_j, ω_l) = ∇·(ω_l∇^⊥ψ_j):
- l = 0 (TARGET): G = ω₀∇^⊥ψ_m, and Ŵ³V|ω₀||∇ψ_m| = (Ŵ_L|ω₀|)(Ŵ²V(1+ℓ)|∇ψ_m|) ≤ e_L·a₁^L. **CLOSED**, coefficient 1. The Hölder part uses the constant-1 product rule. By §2 the flux data map back into a₁^L, so the row is self-consistent.
- j = 0: G = ω_m∇^⊥ψ₀, and Ŵ³V|ω_m||∇ψ₀| ≤ d·sup|∇ψ₀|. This needs only an UNWEIGHTED a₀, which is weaker than the current Ŵ-weighted a₀·b. It is still hostage to K0G/J0SM (sup|∇ψ₀| under Ŵ² data).
- j, l ≠ 0: G = ω_l∇^⊥ψ_j, and Ŵ³V|ω_l||∇ψ_j| ≤ d·a₁^L/(Ŵ²V(1+ℓ)) ≤ d·a₁^L. b is no longer used in Lip.
- Ω term mΩ^hω_m: this is not a divergence. As a curl it is ∇^⊥·(mΩ^h u_m), which by §3 closes only in unlogged a₁. Two options: (i) accept it in pointwise-f form and deliver a₁ from it via the special structure ω_m = curl u_m (§3, one log short, OPEN); or (ii) keep a₁ UNLOGGED at the Ω-row level. That is impossible, because a₁ is one norm.
  **This is the one remaining gap: the Ω monomial is one CZ log short.** It sits in the c·(·) pair, so it is linear in the phase perturbation.
- Residual F(x̄) at k ≠ 0 must also be given in flux + curl form. Its J-terms are already in that form. ∂₁ω̄ = ∇·(e₁ω̄) and Δω̄ = ∇·∇ω̄ also need ∇ω̄ in Ŵ³V (a certificate requirement, not a proof gap).
Y1 redesign: Σρ^{|k|} inf{|G_k|_{C^α_{Ŵ³V}} + |F_k|_{C^α_{Ŵ²V(1+ℓ)}} + |∇^⊥·F_k|_{C^α_{Ŵ³V}} : g_k = ∇·G_k + ∇^⊥·F_k}, with NO free pointwise f.

## 5. Status
- PROVED: flux → a₁^L with a log-absorption factor ≤ 7.14 (≤ 2.35 / 1.50 at R = 50 / 200). The target l=0 row closes at coefficient 1, and a₁^L may carry |j|.
- PROVED NEGATIVE: pointwise Ŵ³V data do not give a₁ even without the log. This corrects NORM_RB §5(i)–(ii), and it affects R-b independently of option (b).
- OPEN: the Ω monomial (curl form) is one CZ log short in a₁^L (§3). The cylinder correction constant is missing (dipole, structurally fine). C_H, C_ω and C_u are not evaluated; they are ∫ of explicit exponential k≠0 kernels, like NORM_RB §5(i).
- Option (b) as a whole remains DEAD because of the j=0, k=0 monomial (RBWB, J0SM). This item removes only the k≠0 l=0 obstruction.
