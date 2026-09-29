# ASM_SCHURD — coupled tail inverse d via a 2×2 mixed-multiplier Schur step (asm-schur-d-coupled)
Pure math. The only computation was a few seconds of evaluating the closed formula. This targets referee ERROR 2 of asm-schur. It is COMPLEMENTARY to ASM_TAILJOINT (asm-tail-joint, awaiting referee) and does not duplicate it: TAILJOINT uses one multiplier and pays the full G on q_sp (κ=G/(νk_min²)). This item uses a block multiplier and pays only the tail G_h on q_sp, at the price of a coupling term γ ∝ a²/ν.

## Setting (same as ASM_TAILJOINT, with H0–H3 unchanged)
q = x + y, where x = Q_t q (|k|≥k₀) and y = Q_sp q (|k|<k₀, m>M). The two parts are L²_τ-orthogonal (H0). Split x̄ = x̄₀ + x̄_osc (j=0 and j≠0 harmonics). Only x̄_osc maps Q_sp↔Q_t (PROVED: a j=0 coefficient preserves k). Coupling data (NEW inputs):
- a := sup_τ‖U_osc(τ)‖_∞ ≤ Σ_{j≠0}‖U_j‖_∞.
- c := the constant in ‖BS(φ)·∇Ω̄_osc‖ ≤ c‖φ‖.
- G_h: |⟨BS(φ)·∇Ω̄,φ⟩| ≤ G_h‖φ‖² for φ∈Q_sp. κ_h := G_h/(νk_min²) < 1, and ν' := ν(1−κ_h).
- Also Poincaré ‖∇y‖ ≥ k_min‖y‖, and U, G, C, Y₀ as in Lemma 1.

## Theorem (PROVED given the inputs)
Let s := a + c/k_min, γ := s²/ν', λ := 1 + s/(ν'k_min), and
  μ_S := k₀Ω − U√((G+γ)/ν) − C − γ    ("min-margin minus coupling").
If μ_S > 0, every solution of Q DF q = f with ‖f‖ = F satisfies
  ‖x‖ ≤ t²F, where t = [U√(λ/ν) + √(U²λ/ν + 4μ_Sλ)]/(2μ_S),
  ‖y‖ ≤ (s t²/ν' + 1/(ν'k_min)) F/k_min,
  d_S := √(t⁴ + ((s t²/ν' + 1/(ν'k_min))/k_min)²).
The same bound holds on (k,m)-Galerkin truncations, which gives existence [ARGUED, standard, as in TAILJOINT].

Proof. Write g_t = ‖∇x‖ and g_sp = ‖∇y‖.
(S) Pair the Q_sp equation with y. Transport by x̄₀ vanishes. The cross transport term is ⟨U_osc·∇x, y⟩ = −⟨U_osc·∇y, x⟩ (div U_osc = 0, homogeneous BC) ≤ a g_sp‖x‖. Stretching gives G_h‖y‖² + c‖x‖‖y‖. With ‖y‖ ≤ g_sp/k_min:
  ν'g_sp ≤ s‖x‖ + F/k_min, so g_sp ≤ (s/ν')‖x‖ + F/(ν'k_min).
(E_t) Pair the Q_t equation with x: νg_t² ≤ G‖x‖² + (F + a g_sp + c‖y‖)‖x‖. By (S), a g_sp + c‖y‖ ≤ s g_sp ≤ γ‖x‖ + sF/(ν'k_min). Hence νg_t² ≤ (G+γ)‖x‖² + λF‖x‖, and so g_t ≤ √((G+γ)/ν)‖x‖ + √(λF‖x‖/ν).
(T) Pair the Q_t equation with ∂_τx. The Δ term integrates to 0, and ‖∂_τx‖ ≥ k₀‖x‖, so k₀Ω‖x‖ ≤ F + U g_t + C‖x‖ + s g_sp ≤ λF + (U√((G+γ)/ν) + C + γ)‖x‖ + U√(λF‖x‖/ν).
So μ_S‖x‖ ≤ λF + U√(λF‖x‖/ν). This is a quadratic in √(‖x‖/F) with root t. Then ‖y‖ ≤ g_sp/k_min. ∎
Note: this is the requested form d ≈ 1/(min-margin − coupling) with coupling γ + U(√((G+γ)/ν) − √(G/ν)). μ_sp does not appear as a separate min: q_sp is eliminated exactly, and its margin enters through ν' > 0 (κ_h<1). The naive formula d ≤ 1/(min(μ_t,μ_sp) − ‖D_ts‖) in plain L² is NOT valid, because D_ts contains U_osc·∇, which is unbounded L²→L². The block multiplier (∂_τ on Q_t, identity on Q_sp) plus the antisymmetry of the cross transport is what makes the step work.

## Indicative numbers (INDICATIVE: ν=.04, U=1.18, G=2.624, C=3.24, Ω=.38249, k_min=15, G_h≈3 (so κ_h=0.33); a and c are MISSING and scanned)
| a | c | k₀=36 | k₀=48: μ_S, d_S | k₀=72: μ_S, d_S |
|---|---|---|---|---|
| 0.05 | 0.5 | μ_S=0.25, d≈700 | 4.84, 2.4 | 14.0, 0.44 |
| 0.1 | 0.5 | FAIL | 3.75, 4.3 | 12.9, 0.56 |
| 0.2 | 0.5 | FAIL | 0.33, 580 | 9.5, 1.15 |
| 0.05 | 3.24 | FAIL | FAIL | 8.1, 1.6 |
| ≥0.2 | 3.24 | FAIL | FAIL | FAIL |
- This beats TAILJOINT (k₀=48: d_Q=7.3; k₀=72: 1.02) only if a ≲ 0.1 and c ≲ 0.5 (the oscillating part of x̄ is weak on the tail scale). Otherwise TAILJOINT is better. The final d is min(d_Q, d_S): both are valid bounds under their own hypotheses.
- k₀=36 fails in both routes at M=30. This confirms TAILJOINT's warning: plan k₀ ≥ 48.
- The ASM_SCHUR §6 value d≈1.03 at k₀=36 is not supported by either coupled bound.

## Status
PROVED: the theorem, given the inputs. INDICATIVE: all numbers. MISSING (rigorous): a = sup‖U_osc‖_∞, c, G_h, k_min, and U, G, C at ν=0.04. The forward team's orbit coefficients give a directly, from Σ_{j≠0}‖U_j‖_∞. The norm conversion to the P-norm (E_ts/E_st) is still open, as in ASM_SCHUR.
No MORNING_RUNS entry: evaluating a from existing coefficient files is not yet certain to close the gap, because G_h and k_min are also missing.
