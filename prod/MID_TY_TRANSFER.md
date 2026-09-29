# MID_TY_TRANSFER — transfer constants between Ỹ and the ℓ¹_ρ / L² norms of the Schur P–Q and tail algebra (middle item mid-ty-transfer, prefix mid_tt_)
Pure mathematics. The only run was mid_tt_check.py (<1 s). It evaluates closed-form constants and uses no orbit data. No MORNING_RUNS entry.
Standing direction followed (all 15 agents): hand over a computation only when absolutely sure, with the referee's agreement, that the small computation closes the gap. No such computation exists for this item.
Reused, not redone: Ỹ = Y∘S⁻¹ with σ = r²Th³ (MID_TRUNC_YWEIGHT); row functionals Φ_nm and Lemma 1 (MID_NORMTRANSFER §1, accepted with caveats); E_ts = ∞ as posed (ASM_L2P §2); Ŵ² = (1+r)(1+min(r−x₁,1)) ≥ 1+r (ASM_YNORM).

## 0. What is needed
The NK inverse is A = Ã S, and Ã is assembled by Schur from DF̃ in P = ℓ¹_ρ coefficient rows (n≤N, |m|≤M, |k|<k₀) plus the time tail Q in L²/V'. So NK needs
  ‖Ã‖_{Ỹ→X} ≤ ‖Schur inverse‖_{ℓ¹_ρ(P)⊕L²(Q) → X} · E,   E := ‖Ỹ → ℓ¹_ρ(P) ⊕ L²(Q)‖.
That is the direction Ỹ → coefficients ("E_st-type", into the Schur inputs). The reverse direction, ℓ¹_ρ → Ỹ, is C₁, C₂, C₃ (MID_TRUNC_YWEIGHT §5, PROVED).
The finite P row span is the key point: a single coefficient row is a bounded functional on a weighted sup space. Only the infinite span is unbounded.

## 1. Lemma TT1 (Ỹ1 → ℓ¹_ρ P rows, k ≠ 0) [PROVED]
By MID_NORMTRANSFER §1, c_knm(F̃) = ∫ F_k Φ_nm dx_phys with F = σ⁻¹F̃, Φ_nm = κ_n Th² g_n(x) e^{−imφ}, and dx_phys = (L/2) r² Th dx dφ.
Since |F_k| ≤ Ŵ⁻³·(sup Ŵ³σ⁻¹|F̃_k|):
  |c_knm| ≤ κ_n (L/2) ∫∫ σŴ⁻³ |g_n| dx dφ · sup Ŵ³σ⁻¹|F̃_k|.
Then use two facts.
- ∫₀^{2π} σŴ⁻³ dφ ≤ r²(1+r)^{−3/2}·2π(1+3a²/2) ≤ s_max := 5π R²(1+R)^{−3/2}. This uses Ŵ² ≥ 1+r and the average ⟨Th³⟩ = 1 + 3a²/2 ≤ 5/2. The function is increasing in r.
- Cauchy–Schwarz with the weight (1−x²)^{3/2}: ∫|g_n| dx ≤ √(h_n·3π/8). Then κ_n(L/2)√(3πh_n/8) = √3/(2π√p_n), where p_n = (n+1)(n+3).
Time weights ρ_t^{|k|} are the same on both sides, so the bound holds harmonic by harmonic:
  **E_P1 := ‖Ỹ1 → ℓ¹_ρ(P)‖ ≤ (√3/2π)·s_max·Σ_{n≤N} ρ_x^n p_n^{−1/2}·Σ_{|m|≤M} ρ_φ^{|m|}.**
Numbers at ρ = 1 (closed form, evaluated numerically):
| R, N, M | s_max | Σ p_n^{−1/2} | E_P1 |
|---|---|---|---|
| 100, 40, 30 | 154.8 | 3.445 | 8.96e3 |
| 100, 64, 40 | 154.8 | 3.893 | 1.35e4 |
| 25, 32, 24 | 74.1 | 3.236 | 3.24e3 |
The (2M+1) factor is intrinsic: the ℓ¹ sum over m of a sup-norm dual is sharp up to a constant. The factor grows only like ln N in n.
Note: the σ inside the dual weight cancels the r² from the Jacobian, up to Th. The Ỹ weight is exactly the right dual. Plain Y on F̃ would cost a further factor of up to σ_max (MID_TRUNC_YWEIGHT §4).

## 2. Lemma TT2 (Ỹ2 → ℓ¹_ρ P rows, k = 0) [PROVED for the div part; mass: see caveat]
If σ⁻¹F̃₀ = ∇·G, then, because Φ_nm = 0 on r = 1 and r = R, c_0nm = −∫ G·∇Φ_nm dx_phys. So
  |c_0nm| ≤ ‖Ŵ⁻²‖_{L²(D_R)}·‖∇Φ_nm‖_{L²(D_R)}·sup Ŵ²|G|,  ‖Ŵ⁻²‖² ≤ 2π[ln((1+R)/2) + 1/(1+R) − ½].
  **E_P2 ≤ ‖Ŵ⁻²‖·S_∇**, with S_∇ from MID_NORMTRANSFER Theorem B.
- ‖Ŵ⁻²‖ = 4.644 (R = 100), 3.635 (R = 25).
- E_P2 ≤ 1.78e4 (100/40/30), 3.68e4 (100/64/40), 1.31e4 (25/32/24).
- Caveat: Ỹ2 also allows a mass component. If Ỹ2 means g₀ = ∇·G + μ·χ for a fixed profile χ, then add |μ|·Σρ|∫χΦ_nm|. This is finite, but χ is not fixed in ASM_THEOREM §9.2. OPEN: the definition must be fixed there.
- Y2 and Ỹ2 are not equivalent (MID_TRUNC_YWEIGHT §4). TT2 needs only Ỹ2.

## 3. Lemma TT3 (Ỹ1 → L²(Q), time tail) [PROVED]
Q is the time-only projector onto |k| ≥ k₀. It is L²-orthogonal in normalised time, and ℓ² ≤ ℓ¹ ≤ ρ-weighted ℓ¹.
- (a) Tail in ORIGINAL rows (D = QDFQ; MID_MIXED_SCALING): ‖QF‖_{L²(τ;L²(D_R))} ≤ ‖Ŵ⁻³‖_{L²(D_R)}·‖F̃‖_Ỹ1, with ‖Ŵ⁻³‖² = 2π[3/8 − 1/(1+R) + 1/(2(1+R)²)].
  **E_Q = 1.515 (R = 100), 1.456 (R = 25).** The factor is ≤ 1.535 on the uncut exterior. The same bound holds in W′ ⊃ L², because ‖·‖_W ≥ ‖·‖_{L²}. This agrees with ASM_L2P Lemma 1: S is invisible here because Ỹ = Y∘S⁻¹.
- (b) Tail in CLEARED rows (QDF̃Q in L²): the constant is ‖σŴ⁻³‖_{L²(D_R)} ≈ 5.4e3 (R = 100), 6.3e2 (R = 25). This is a numerical quadrature of a PROVED formula, with ⟨Th⁶⟩ ≤ 14.44. It grows like R^{3/2}.
  **Recommendation (PROVED comparison): measure the tail in original rows (a).** Route (b) costs a factor of about 3.5e3.

## 4. The reverse direction (tail/coefficients → Ỹ, "E_ts") [PROVED, negative plus replacement]
- L²/H¹ tail → Ỹ1 is infinite. Proof: ASM_L2P §2 concentration example. Multiplying by S changes norms only by factors in [1/σ_max, 64], so infinity is preserved.
- Consequently ℬ (Q → P rows) must never be measured into Ỹ. It must be measured into ℓ¹_ρ(P), which is MID_NORMTRANSFER Theorem B (b̂). Ỹ enters only through E above, at the entry point of Ã. That is the harmless direction.
- ℓ¹_ρ(P) → Ỹ is C₃ ≤ 18374, C₂ ≤ 1293, C₁ ≤ 128 (MID_TRUNC_YWEIGHT §5). It is needed only if a P-side output is re-measured in Ỹ. The standard NK chain does not do this.

## 5. Assembled statement [PROVED given the Schur inverse bound]
  ‖Ã‖_{Ỹ→X} ≤ ‖𝒟F̃⁻¹‖_{ℓ¹_ρ(P)⊕L²(Q) → X_P⊕W_Q} · max(E_P1 + E_P2 (+ mass term), E_Q)
Here the maximum is taken row-type-wise: the ℓ¹ sum over row types is bounded by the sum of their E's.
- For R = 100, N = 40, M = 30: E_P ≤ 2.7e4 and E_Q = 1.515.
- INDICATIVE: the P constant is large, as in the MID_NORMTRANSFER structural finding. The rigorous finite alternative is to keep Ã's P block as a finite matrix, and apply it to the exact row functionals c_knm(F̃(x̄)) (for Y₀) and to column bounds (for Z). Then E_P1 is used only where a genuinely unknown Ỹ vector enters, namely the Z₂/Lipschitz term. This route adds no computation beyond the residual script.

## 6. Status
| piece | status |
|---|---|
| E_P1 (Ỹ1 → ℓ¹_ρ P), closed form | PROVED; the numbers are evaluations of a closed form |
| E_P2 (Ỹ2 div part → ℓ¹_ρ P) | PROVED, given MID_NORMTRANSFER Lemma 1 |
| Ỹ2 mass component | OPEN (the definition of χ in ASM §9.2) |
| E_Q (Ỹ1 → L²(Q)) = 1.515 (original-row tail); cleared-row tail ≈ 5.4e3 | PROVED / quadrature |
| E_ts into Ỹ = ∞; replaced by b̂ into ℓ¹_ρ(P) | PROVED (reuse) |
| Ỹ3 (ψ graph rows), Ỹ4–6 | NOT DONE: the ψ graph norm of §8.2 is not written out. Ỹ4–6 are finite-dimensional boundary rows; the same functional argument applies with the trace |
| W_Q → X (sup) for the tail output | OPEN, not this item: in 2D, H¹ does not embed in sup ("pure-V fails", mid-normtransfer) |
