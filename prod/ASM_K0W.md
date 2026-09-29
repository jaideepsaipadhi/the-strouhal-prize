# ASM_K0W — weight of ω₀ in X₀ for the v̄₁ω₀ half of E_n0 (item asm-k0pm1-weight, prefix asm_k0w_, round 1, awaiting referee)
Pure math. Nothing was run. No MORNING_RUNS entry.
Norms: R1 (ASM_R1ADOPT) on k=0 (e = |ω₀|_{C^α_W} uncapped, a₀ = |∇ψ₀|_{C^α} weight 1) and R-b (ASM_NORM_RB §1–2) on k≠0
(a₁ in Ŵ²V, d in Ŵ³V, Y1 = flux + pointwise, both C^α_{Ŵ³V}). Background x̄: ā₁ := a₁(x̄), d̄ := d(x̄).

## 1. Answer to K0PM1 referee caveat 2 [PROVED]
ω₀ does NOT need the Y₁ weight (Ŵ³V or W²). The weight W of e is enough, because the Y₁ weight of the product is split
between the two factors, and the background velocity v̄₁ = ∇^⊥ψ̄₁ carries Ŵ²V:
  Ŵ³V|ω₀ v̄₁| = (Ŵ/W)·(W|ω₀|)·(Ŵ²V|v̄₁|) ≤ e(h)·ā₁        (Ŵ ≤ W pointwise, h = 1 cap).
This is the l=0 row L3 of ASM_R1ADOPT with the roles of h and x̄ swapped. E_n0 = D_x B(x̄,·) restricted to 0 → ±1, and
B is bilinear, so the Lip row bounds bound DF directly. Hölder part: the multiplier q′ = Ŵ/W has L_{q′} ≤ π (RBWA §1), and
the C^α_w product rule has constant 1. Hence
  ‖v̄₁ω₀‖_{Y₁} ≤ (1+θ_H π)·ā₁·e(h).
K0CYL variant (w_{Y₁} = W²): W²|ω₀v̄₁| ≤ (W|ω₀|)(W|v̄₁|). This needs v̄₁ only in W, which is weaker again.
The "mismatch" in the referee caveat came from putting the whole Y₁ weight on ω₀. The requirement is on x̄ instead:
ā₁ < ∞, i.e. v̄_j decays like Ŵ^{-2}V^{-1} ~ r^{-1-σ} for j≠0. That holds for an exponentially decaying (Oseen, k≠0)
exterior ω̄_j with Γ̄_j = 0 (NORM_RB §5(ii)).

## 2. The other half v₀ω̄₁, and retiring a₀^∞ [PROVED]
Under R1, a₀ = sup|∇ψ₀| (weight 1) is already an X component on the whole domain (r > R included). So K0PM1's added
component a₀^∞ = sup_{r>R}|v₀| ≤ a₀ is redundant. Drop it. K0PM1's b̄₁ is exactly the k=±1 part of d̄:
  Ŵ³V|v₀ ω̄₁| ≤ (|v₀|)(Ŵ³V|ω̄₁|) ≤ a₀(h)·d̄/|k|,   Hölder ≤ (1+θ_H)·a₀·d̄, with no multiplier.
This is the ASM_R1ADOPT row "m≠0, j=0 flux ≤ d·a₀".

## 3. Resulting bound (fixes the norm mismatch)
  ‖E_n0 h‖_{Y₁} ≤ (1+θ_H π)·(ā₁·e(h) + d̄·a₀(h)) ≤ (1+θ_H π)·max(ā₁, d̄)·‖h‖_{X₀}.
All weights are the adopted X₀ weights (e in W, a₀ in 1), and the output is in the adopted Y₁ (Ŵ³V, C^α). No new X
component is needed. The K0PM1 status row "‖E_n0‖ finite on X₀ ⊕ a₀^∞, b̄₁ < ∞" becomes "‖E_n0‖ ≤ (1+θ_Hπ)max(ā₁,d̄) on X₀",
and the "C^α part MISSING" note is closed by the constant-1 product rule plus L_{q′} ≤ π.

## 4. What remains (not closed here)
- Deliverability of a₀ (weight 1) on r > R still needs the velocity of the trace correction h (K0PM1 §2, MISSING).
  This is an A-side issue, not a Y₁-weight issue.
- ā₁, d̄ are x̄ data (forward team). Size is ESTIMATED only: ā₁(200) ≈ 0.066 (ASM_ETA0N). The smallness problem
  η₀ₙ ≳ ‖A‖ā₁ > 1 (ASM_ETA0N) is untouched. This item fixes norms, not size.
- Hölder constant: θ_H π uses the RBWA bound L_{q′} ≤ π, which is still awaiting its referee.
