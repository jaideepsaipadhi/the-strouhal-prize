# ASM_YNORM — one fixed X/Y pair and one Lipschitz constant (assembly item asm-lip-reconcile-Y, prefix asm_ynorm_)
Pure mathematics. Nothing was run. Inputs: ASM_LIPSCHITZ §3–4 (accepted with caveats), ASM_THEOREM §9.1–§10 (Lemma P / E1 fix), ASM_WRES §2–3 (capped weight).
No MORNING_RUNS entry: no small computation is certain to close the remaining named constants (see §6). Directive followed: hand over computation only when absolutely sure, with the referee's agreement, that it closes a gap.

## 0. Result
In the single X/Y fixed in §1–2, for every x in B(x̄, r):

  ‖DF(x) − DF(x̄)‖_{X→Y} ≤ Lip·‖x − x̄‖_X,

  **Lip = max( 1 + ℓ₁ + m₁ , ℓ₂ + m₂ , 1 ) + L_ext + L_mix**   (in general ≤ 1 + ℓ₁ + m₁ + ℓ₂ + m₂ + L_ext + L_mix).

- 1: interior rows (bilinear J + Ω∂_s, k=0 flux). [PROVED, ASM_THEOREM §10.3, weight-independent per ASM_WRES §3]
- ℓ₁, m₁: the first Ω-derivative of the k≠0 DtN operators Λ_k, M_k, in the fixed row weights. This is L_Λ from ASM_LIPSCHITZ §4. [PROVED structure; values ESTIMATED: ℓ₁ ≈ 1; m₁ MISSING]
- ℓ₂, m₂: the second Ω-derivative, contracted with the x̄ trace. ℓ₂ ≈ 7e-4·ρ [INDICATIVE]; m₂ MISSING.
- L_ext = 0 and L_mix = 0 if the exterior nonlinearity is not in F and there is no H¹ tail block. Otherwise they are the ASM_LIPSCHITZ §6 quantities, still MISSING in these weights.
- Estimated value: **Lip ≈ 2 + m₁** (this is not a proof). That replaces the ASM_LIPSCHITZ "≈5". ASM_THEOREM §10 "Lip ≤ 1" is correct for the interior rows only.

## 1. The fixed weight
Use the capped weight of ASM_WRES §2 everywhere, including the DtN rows:
  Ŵ² = (1+r)(1+min(r−x₁, h)), h = 1.
On r = R = 100: Ŵ³ goes from 1.02e3 (θ = 0) to 2.87e3 (x₁ ≤ R−1). The ratio max/min on the circle is 2^{3/2} = 2.83. [hand-verified]
ρ ≥ 1 (required by §10.3). The Ω weight is w_Ω = 1 (see §5 for the rescaling option).

## 2. X and Y (a SUM of seminorms in each)
X: ‖x‖_X = a + b + c + d + e + |D| + (graph terms of ASM_THEOREM §8.2), where
  a = Σ_k ρ^{|k|} sup Ŵ|∇ψ_k|,  b = Σ_k ρ^{|k|} sup Ŵ²|∇ω_k|,  c = w_Ω|Ω|,
  d = Σ_{k≠0} ρ^{|k|}|k| sup Ŵ³|ω_k|,  e = sup Ŵ|ω₀| (an INDEPENDENT component: Lemma P fails under Ŵ, ASM_WRES §3b).
Y: ‖g‖_Y = sum of the following row-group norms:
  (Y1) vorticity rows, k≠0: Σ ρ^{|k|} sup Ŵ³|g_k|;
  (Y2) vorticity row, k=0: inf{ sup Ŵ²|G| : g₀ = ∇·G } + |mass| (ASM_THEOREM §9.2);
  (Y3) ψ rows and wall rows: the graph/elliptic norms of §8.2 (affine rows, so they do not enter Lip);
  (Y4) **DtN ω-rows at r = R**, k≠0: Σ_{k≠0} ρ^{|k|} sup_θ Ŵ(R,θ)³|g_k(θ)|. k=0 ω-DtN rows: sup_θ Ŵ(R,θ)²|g₀(θ)|. These are Ω-free and affine.
  (Y5) **DtN ψ-rows at r = R**, all k: Σ_k ρ^{|k|} sup_θ Ŵ(R,θ)|g_k(θ)|. This is the weight of ∇ψ, since the row is ∂_rψ − Λ^Lap ψ − M_k ω.
  (Y6) |phase row| + |F_D row|, which are linear.
Rule: every DtN row carries the X-weight of the field it constrains (Ŵ³ for ω_k, k≠0; Ŵ for ψ-flux rows). This implements the ASM_LIPSCHITZ §4 recommendation with Ŵ in place of W.
Trace fact: t_k(ω) := sup_θ Ŵ(R,θ)³|ω_k(R,θ)| ≤ sup Ŵ³|ω_k| holds by continuity up to r = R. So Σ_{k≠0} ρ^{|k|}|k| t_k ≤ d.

## 3. The DtN contribution, re-expressed in these weights
Take the row T_k(Ω, ω) = Λ_k(Ω)ω_k (and the same with M_k), k≠0. Write δ = x − x̄ and h for the direction. Then
  [DT(x) − DT(x̄)]h = [Λ(Ω) − Λ(Ω̄)]h_ω + Λ′(Ω)δ_ω·h_Ω + [Λ′(Ω) − Λ′(Ω̄)]ω̄·h_Ω.
Named constants (operator norms on L^∞(Ŵ(R,·)³) of the trace, sup over |Ω − Ω̄| ≤ r/w_Ω):
  Λ′*_k = sup‖∂_ΩΛ_k‖,  Λ″*_k = sup‖∂²_ΩΛ_k‖.
  M′*_k and M″*_k are the same from L^∞(Ŵ³) into L^∞(Ŵ).
  ℓ₁ = sup_{k≠0} Λ′*_k/|k|,  ℓ₂ = Σ_{k≠0} ρ^{|k|} Λ″*_k t_k(ω̄),  and m₁, m₂ likewise.
Summing over k with ρ^{|k|} and using the trace fact gives
  ‖(Y4)+(Y5) part‖ ≤ (ℓ₁+m₁)(c_δ d_h + c_h d_δ)/w_Ω + (ℓ₂+m₂) c_δ c_h/w_Ω². [PROVED given the named constants]
Interior (ASM_THEOREM §10.3, valid for Ŵ): the bound is ≤ a sum of eight distinct monomials of (a+b+c+d+e)_δ(a+b+c+d+e)_h, and c_δd_h and c_hd_δ appear among them with coefficient 1. c_δc_h does not appear. Adding the two bounds, the coefficient of each monomial is at most max(1+ℓ₁+m₁, ℓ₂+m₂, 1) (w_Ω = 1). That gives §0. [PROVED given the named constants]
Consistency checks:
- The Lipschitz statement is centred at x̄. That is all the Y/Z₀/Z₂ lemma needs, and it covers the ball B(x̄, r) and B(x̄, r*) (harness caveat 1).
- The r-dependence enters only through the Ω-range in Λ′*, Λ″*.

Values:
- ℓ₁ [ESTIMATE]: the principal symbol of ∂_ΩΛ_k is the scalar −∂_Ωκ_k, with |∂_Ωκ_k| = |k|/|1+4iνkΩ|^{1/2} ≤ |k|. A scalar commutes with the Ŵ-conjugation. So ℓ₁ ≈ 1. Only the O(k)(∂_θ + a sinθ)²/(κR)² correction sees the weight, and conjugating by it costs at most the circle ratio 2.83. [ESTIMATE; no rigorous L^∞ operator bound yet]
- ℓ₂ [INDICATIVE]: |∂²_Ωκ_k| ≤ 2νk² = 0.08k². The outer-ring |ω̄₁| = 1.6e-6 comes from the inferred npy layout. So t₁ ≤ 2.87e3·1.6e-6 = 4.6e-3, and with ±k the result is ℓ₂ ≈ 2·0.08·4.6e-3·ρ = 7.4e-4·ρ. The k = 2, 3 terms are ≲ 1e-8.
- m₁, m₂: MISSING. Row weight ratio Ŵ(R)/Ŵ(R)³ ≤ 1/101. But ∂_ΩM_k contains the downstream exterior layer, whose length is ~1/(νk²Ω²) ≈ 171 ≫ R. So a factor O(k·171/R) cannot be excluded without an estimate. Plausibly m₁ = O(1). It has not been bounded.

## 4. Reconciliation with the earlier statements (errors found)
1. ASM_LIPSCHITZ's interior 2 is the same bound as ASM_THEOREM's 1. §3 of ASM_LIPSCHITZ bounds 2ab+αb+βa ≤ 2(a+α)(b+β), which uses a crude factor 2. Counting distinct monomials, as in §10.3, gives 1. Adopt 1.
2. ASM_LIPSCHITZ §4 has "2·sup(Λ′+M′)/(1+|k|)". The factor 2 counts c_δd_h + c_hd_δ twice, so in the monomial count the correct coefficient is ℓ₁+m₁. Its X had (1+|k|); the adopted d has |k| (k≠0). These agree up to a factor ≤ 2 at k = 1, and |k| is adopted.
3. ASM_LIPSCHITZ §4 has "+ r·Σρ^kΛ″…". In a Lipschitz constant, the Λ″ term contributes ℓ₂ with **no factor r**. The r belongs to Z₂r, not to Lip. ASM_WRES §3c "4e-4 r" should read ℓ₂ ≈ 7e-4ρ (the ±k doubling is included).
4. "Total ≈ 5" (2+2+0.02+L_mix) is superseded by §0.
5. ASM_THEOREM §10 "Lip ≤ 1" is correct for the interior rows only. It omitted the Ω-analytic k≠0 DtN rows (ASM_THEOREM §8.1's "F exactly quadratic" is false there, as the referee accepted).

## 5. Option: absorb ℓ₁ into the Ω-weight
With w_Ω = 1+ℓ₁+m₁, the coefficients become 1 and (ℓ₂+m₂)/w_Ω², so Lip = 1 (+L_ext+L_mix) if ℓ₂+m₂ ≤ w_Ω². The cost is that the Ω-output row of A is multiplied by w_Ω in ‖A‖_{Y→X}. Z₂ = Lip·‖A‖ changes by at most max(1, factor on the Ω row), so this is bookkeeping, not a gain. It is recommended only if the Ω column of A is small.

## 6. Status and what remains
| piece | status |
|---|---|
| fixed X (a,b,c,d,e,|D|, Ŵ, h=1, ρ≥1) and Y (Y1–Y6 incl. DtN weights) | DECIDED here |
| monomial-count combination, Lip formula §0 | PROVED given ℓ₁, m₁, ℓ₂, m₂ |
| ℓ₁ ≈ 1 | ESTIMATE (principal symbol) |
| ℓ₂ ≈ 7.4e-4ρ | INDICATIVE (inferred npy layout) |
| m₁, m₂ (∂_Ω of the exterior Biot–Savart M_k in Ŵ→Ŵ³ weights) | MISSING (math) |
| L_ext, L_mix in Ŵ | MISSING (unchanged from ASM_LIPSCHITZ §6) |
Remaining work, all math:
- a rigorous L^∞(Ŵ³) bound for ∂_ΩΛ_k via the exterior Oseen-periodic Dirichlet resolvent (ASM_LIPSCHITZ §4);
- the same for ∂_ΩM_k, including the long downstream layer;
- a decision on whether the exterior forcing stays in F.
