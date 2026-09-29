# ASM_TAILJOINT — joint coercivity of 𝒟 = QDFQ on Q = Q_t ∪ Q_sp (asm-tail-joint)
Pure math. The only computation was evaluating the closed formula below (seconds). This replaces ASM_SCHUR §3 "d ≤ 1/min(μ_t, μ_sp)" (referee ERROR 2).

## Setting and hypotheses (same as Lemma 1 / round 6; nothing new is assumed except H4)
Q DF q = f, where q, f ∈ Q, τ-periodic, and DF q = Ω∂_τ q − νΔq + U(τ)·∇q + BS(q)·∇Ω̄(τ).
Norms: ‖·‖ = L²(period; L²), x=‖q_t‖, y=‖q_sp‖, N=‖q‖, g=‖∇q‖, F=‖f‖.
- H0 (structural, PROVED). Q_t = {|k|≥k₀} and Q_sp = {|k|<k₀, m>M} have DISJOINT time-harmonic supports. So they are orthogonal in L²_τ for any spatial pairing: N²=x²+y², g²=g_t²+g_sp², ‖∂_τq‖² ≥ k₀²x². Q commutes with ∂_τ, and ⟨Qh,q⟩=⟨h,q⟩ for q∈Q.
- H1. ⟨U·∇q,q⟩=0 (div U=0, homogeneous BC), and ∫_period⟨Δq,∂_τq⟩=0. These are the same as Lemma 1.
- H2. |⟨BS(q)·∇Ω̄,q⟩| ≤ G‖q‖² and ‖BS(q)·∇Ω̄‖ ≤ C‖q‖, pointwise in τ. These are Lemma 1's constants, with Y₀ = ‖U‖_∞√(G/ν) + C.
- H4 (new input). Spatial Poincaré on the high space: ‖∇φ‖ ≥ k_min‖φ‖ for φ with m>M, and κ := G/(νk_min²) < 1. (k_min = min M/(rΘ_φ), the round-6 quantity. Physical-L² orthogonality of the mapped modes is shared with round 6.)

Remark (PROVED): cross-coupling Q_t↔Q_sp happens only through the OSCILLATING part of x̄ (j≠0), because the j=0 part preserves k. In the joint energy identity the transport cross terms cancel exactly (H1 on the whole q). Only the stretching term G couples the two blocks, so no 2×2 Schur with a U_osc/ν factor is needed. (A 2×2 Schur in H¹_ν was tried first: it loses ‖U_osc‖²/(ν_eff·...) ≈ 15 ≫ μ_t, so it FAILS.)

## Theorem (PROVED under H0–H4). One common norm L²(τ;L²) with H¹ graph
Let w = k₀Ω, μ̃ = w√(1−κ) − Y₀, e = 1/(νk_min² − G), A = 1 + e·w√(1−κ). If μ̃ > 0, then every solution satisfies
  ‖q‖ ≤ d_Q F,  d_Q = t², t = [U/√ν + √(U²/ν + 4μ̃A)]/(2μ̃),
  ‖∇q‖ ≤ (√(G/ν)·d_Q + √(d_Q/ν)) F.
The joint margin is μ_Q = k₀Ω − Y₀/√(1−κ). As κ→0 and e→0 this reduces to Lemma 1 on Q_t.

Proof.
(E) Energy: pair with q; transport vanishes by H1. This gives νg_t² + νg_sp² ≤ G(x²+y²) + FN. With νg_sp² ≥ νk_min²y², we get (νk_min²−G)y² ≤ Gx² + FN, hence N² = x²+y² ≤ x²/(1−κ) + eFN, hence N ≤ x/√(1−κ) + eF.
(E′) From the same identity, g² ≤ (GN²+FN)/ν, so g ≤ √(G/ν)N + √(FN/ν).
(T) Pair with ∂_τq. The ν-term integrates to 0 (H1). Ω‖∂_τq‖² ≤ (F + Ug + CN)‖∂_τq‖, and ‖∂_τq‖ ≥ k₀x (H0). So wx ≤ F + Y₀N + U√(FN/ν).
Insert (T) into (E): N√(1−κ)w ≤ F + Y₀N + U√(FN/ν) + eFw√(1−κ). This is a quadratic in √(N/F) with the root t stated above. ∎
Existence: the same a-priori bound holds on every Galerkin truncation of Q by (k,m)-sets, because H0–H4 are inherited. The limit gives surjectivity. [ARGUED, standard]

## Indicative numbers (ν=0.04, U=1.18, G=2.624, C=3.24, Y₀=12.8, Ω=0.38249; INDICATIVE inputs)
| k_min | κ | k₀=36 | k₀=48: μ_Q, d_Q | k₀=72: μ_Q, d_Q |
|---|---|---|---|---|
| 12 | 0.456 | FAIL | 1.01, 76 | 10.2, 2.1 |
| 15 (M=30, rΘ≤2) | 0.292 | FAIL (μ̃=−1.2) | 3.15, 7.3 | 12.3, 1.02 |
| 22 | 0.136 | borderline 0 | 4.6, 2.8 | 13.8, 0.53 |
| 30 | 0.073 | 0.48, 172 | 5.1, 2.0 | 14.3, 0.40 |
- Joint closure at k₀=36 needs κ < 1−(Y₀/k₀Ω)² = 0.136, i.e. k_min > 22 (M ≳ 44 if rΘ_φ ≤ 2). At the planned M=30, k₀=36 FAILS in this argument. k₀ ≥ 40 is needed, and k₀ ≥ 48 is comfortable.
- FLAG: the Q_t-only Lemma 1 with the U√(FN/ν) term kept (κ=e=0) gives d_t = 39 at k₀=36, not 1/μ_t = 1.03 (1.46 at 48, 0.28 at 72). ASM_SCHUR's d ≈ 1.03 dropped that term. If Lemma 1's "+…" hides it differently, the forward team should say how. Either way, the k₀=36 tables in ASM_SCHUR §6 are optimistic by ×40 in d.

## Refinement (formula only; inputs MISSING)
The crude G on q_sp is the whole loss. If S(q) ≤ Gx² + 2G_c xy + G_h y², with G_c from ∇Ω̄_osc only and G_h ≈ |∇Ω̄|/k_min (round 6), then (E) gives y ≤ s·x with s = [G_c + √(G_c² + G(νk_min²−G_h))]/(νk_min²−G_h), and the margin becomes k₀Ω − Y₀√(1+s²) (up to the Y₀ modification from g). G_c and G_h are MISSING. Note that round-6's local |∇Ω̄|≈45 and Lemma-1's G=2.6 are mutually inconsistent as indicative constants; this should be reconciled.

## Status
PROVED: the joint a-priori bound, one norm, and the explicit d_Q (given H0–H4). INDICATIVE: all numbers. MISSING: a rigorous G, C, U, k_min, and the norm-type conversion (E_ts, E_st) to the sup-W³ P-norm, which is unchanged from ASM_SCHUR. No MORNING_RUNS entry: no computation was judged certain to close a gap.
