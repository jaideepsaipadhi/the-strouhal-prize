# ASM_J0SM — j=0 pair ω₀∇^⊥ψ₀ under a slice-mean split (asm_j0sm_, round 1, awaiting referee)
Pure math. Nothing was run. No MORNING_RUNS entry.
Setting: option (b) of RBWB. Y₀ = inf{sup Ŵ²|G| : g₀ = ∇·G}, e_L = |ω₀|_{C^α_{Ŵ_L}}, Ŵ_L = Ŵ/(1+ℓ), ℓ = ln(1+ρ/R).
Reused: C_I^L ≤ 6.99 and C_Φ·Ĉ_tot^L = 909.7 (R=50), both from RBWB and accepted. Also N57V (accepted), U0S2 §1 (the Φ-block is STREAMWISE, u_B = (Φ*g₂)e₁), and K0CX2 (accepted).
Verdict: NEGATIVE. No finite j=0 Lip row exists on option (b) through Y₀, for ANY split of ψ₀ and ANY seminorm on the mean part. Proof below. There is also one new positive structural identity (§3).

## 1. Obstruction A: the split has nothing to split under capped data [PROVED, from accepted K0CX2]
- K0CX2 gives admissible data with sup Ŵ_h²|g_N| = 1 and |u₀[g_N](0)| ≥ 0.0233·ln((1+N)/(1+R)) − 0.452 → ∞.
- The divergent piece is the potential kernel P = J·M(∇E) acting on upstream-sector data. It is not the Φ-block, so the fluctuating part u_F = u₀ − u_M (u_M = Φ-block slice-mean mode) is unbounded at x = 0. So u_F admits no weight ≥ 1, let alone Ŵ(1+ℓ).
- One could put the P-part of the axis slice means into u_M instead, as H*(m₂(y₁)δ(y₂)e₂). But the upstream slice mass is m₂(y₁) ≍ 1 for this data, and ∫dy₁/|y₁| diverges, so u_M(0) = ∞ instead. Since u_M + u_F = u₀ and u₀(0) = ∞, at least one part is infinite at a fixed point. No pointwise X-seminorm can hold it.
- Remark: the divergence comes only from r → ∞, so u₀(x) − u₀(0) is finite. The data shift the free stream by an "infinite constant". This is a failure of Y₀, not of the split.

## 2. Obstruction B: no structural cancellation into Y₀, even where u_M is bounded [PROVED, modulo the accepted N57V axis limit]
Lemma (duality). For every φ ∈ C_c^∞, Y₀(f) ≥ |∫fφ| / ∫Ŵ^{-2}|∇φ|. Proof: ∫fφ = −∫G·∇φ for every representative G. ∎
Construction:
- Take R1-type data g with sup W²|g| ≤ 1. Since Ŵ ≤ W, sup Ŵ²|g| ≤ 1 as well. N57V and U0S2 §1 give u_k := u₀[Ag] with u_k → c e₁, c > 0, on the wake axis.
- u_k varies on the wake scale √X (heat-slice structure of Φ*g₂). So on B((X, ±2), 2) we have |u_k − c e₁| ≤ δ(X) → 0. Also ‖k‖_X ≤ ‖A‖, which is the assumption that the split is deliverable at all.
- Let β ≥ 0 be a fixed unit bump with ∫β = 1. Put x = (X, 2), x̄ = (X, −2), and ω_h = ε(β(·−x) − β(·−x̄)). This is odd under Fix(S). Choose ψ-part 0 if ψ₀ is an independent coordinate. If X is ψ-parametrised, see the remark below.
- With ε = 1/Ŵ_L(x), e_L(h) ≤ C_β. The Hölder part is O(1) because Ŵ_L varies by O(1/√X) on unit balls.
- Test with φ = (y₁−X)[χ(·−x) − χ(·−x̄)], where χ = 1 on supp β and χ is supported in B(0, 2).
Then:
- ∫(u_k·∇ω_h)φ = −∫ω_h u_k·∇φ = −2ε(c + O(δ)).
- ∫Ŵ^{-2}|∇φ| ≤ 2C_χ·max_{B(x,2)}Ŵ^{-2} ≤ 2C_χ'/(1+X), because Ŵ² ≈ W² ≈ 1+X near the axis (WD3).
- So Y₀(∇·(ω_h u_k)) ≥ c'·(1+X)/Ŵ_L(x) ≍ c'·√X·(1+ℓ).
Hence **Lip_{j=0} ≥ c''·√X(1+ℓ(X))/‖A‖ → ∞**, for any X-norm on ψ₀ that keeps A bounded.
Reading:
- The mean mode is locally a constant streamwise velocity. Transporting a small vorticity bump by a constant velocity, c∂₁ω_h, is a genuine element of Y₀, of size Ŵ²·(bump amplitude). A sup-flux norm sees no cancellation.
- The loss is a full power √X, the same as RBWB §4(ii). The slice-mean split relabels the obstruction and does not remove it.
Remark (ψ-parametrised X, U0S2):
- If ω = −Δψ is built into X, the bump h forces u_h ≠ 0. U0S2's Lamb form ∇·(ω_h u_k + ω_k u_h) = ∇·[−(u_h·∇u_k + u_k·∇u_h)^⊥] then needs D₁(u_h) = sup W²|∂₁u_h| ≳ W²(x)ε. That is exactly the Ŵ² weight on ∂u, i.e. on ω, which the lemma shows is necessary.
- A delivers ∂₁u only in W²/(1+ℓ) (U0S2 §4, D₁^L). So the same test gives the sharp residual (1+ℓ) of U0S2. This lemma shows that log is not an artefact: Lip ≥ c·sup_x W²(x)|u_M(x)|/w_ω(x) for any ω-weight w_ω.

## 3. What IS structural (positive) [PROVED, exact algebra]
- On a full slice {y₁ = t}, where the cylinder is not crossed (|t| > 1) and there is decay in y₂, set ω_u = ∂₁u₂ − ∂₂u₁ and use ∇·u = ∇·v = 0.
  m₂(t) := ∫(ω_u v₂ + ω_v u₂)dy₂ = ∂_t ∫(u₂v₂ − u₁v₁)dy₂.
  Check at u = v: ∫ω u₂ = ∂₁∫u₂²/2 + ∫u₁∂₂u₂ = ∂₁∫(u₂² − u₁²)/2.
- So the slice mean of the quadratic j=0 forcing, which is exactly what drives the non-decaying Φ-block (N57V §3(i)), is an exact streamwise derivative ∂₁M with M(t) = ∫(u₂v₂ − u₁v₁)dy₂. This is the "structural cancellation" the item asked for. It holds for the forcing, NOT for the Y₀ norm of the bilinear term.
- Use: if Y₀ is redesigned (V-a) to carry the moment row sup(1+|t|)^{1/2}|M(t)|, or a derivative form, then the mean-mode velocity u_M = ∫∂₁Φ̄(x₁−t, x₂)M(t)dt. It no longer needs m₂ decay.
- Scale check [ESTIMATED]: for the fixed point, M ~ −c²κ√t gives u_M → const, which is consistent with N57V. For Lip over general X directions, the bound |M| ≤ A₁²√t does not give a bounded u_M: ∫ρ^{-3/2}√(x₁−ρ)dρ ~ √x₁. So V-a with M-moments also needs a₀ with decay. OPEN.

## 4. Composite route (bound A∘B, not B into Y₀) [ESTIMATED; not closed]
- Obstruction B uses Y₀ as the intermediate space. The NK step only needs ‖A·DB‖, and A∂₁ = I + νAΔ (symbol iξ₁/(iξ₁+ν|ξ|²) has modulus ≤ 1). So constant-velocity transport is harmless for A∘B.
- For the true mean mode, F = ω_h u_M e₁ is streamwise and lives in the wake paraboloid. The output is ∂₁Φ*F.
  - |∂₁Φ| has slice mass ~ ρ^{-1} and |F| ≲ A₁e_L(1+ℓ)/√y₁.
  - This gives an output ~ A₁e_L·log²X/√X against the target Ŵ_L^{-1} ~ log X/√X.
  - So the composite is ONE log short. The zero slice mean ∫∂₁Φ dz₂ = 0 would remove it, but only if ω_h were Hölder at scale √ρ, which X does not supply.
- Same log as U0S2 D₁. Not a finite row.

## 5. Status
| piece | status |
|---|---|
| option (b): u_F (fluctuating part) with any weight ≥ 1 | FALSE (§1, from K0CX2) |
| structural cancellation of ω₀u_M in Y₀ | FALSE: Lip ≥ c√X(1+ℓ)/‖A‖ (§2, duality lemma + N57V) |
| slice mean of the quadratic forcing = ∂₁∫(u₂v₂−u₁v₁)dy₂ | PROVED (§3) |
| composite A∘B j=0 row | ESTIMATED one log short (§4) |
| finite j=0 Lip row | NOT delivered: proof that it fails as posed |
What remains (design, for the referee):
- The j=0 row cannot close with a sup-flux Y₀ while u₀ has a non-decaying mean. One of the following must change:
  - (i) Y₀ carries V-a moment rows so that u_M → 0. Use §3's M-form, since physical m₂ ≠ 0 (U0S2).
  - (ii) Lip is estimated in composite A∘B form, with an ω₀ seminorm at the wake scale √ρ (anisotropic Hölder) to kill the last log (§4).
- NOT a fix: re-linearising about U∞ + u_M* (Oseen with a modified free stream). The Lip bound concerns the bilinear B(h,k) over all k in X, and §2 shows B: X×X → Y₀ is unbounded whatever k's size is. Only the (NK radius)·Lip product would shrink, and Lip is still ∞.
