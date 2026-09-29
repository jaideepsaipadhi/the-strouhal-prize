# mid_n55_LEAF — corrected ASM N5.5 Schur-closure leaf (item mid-n55-product-rewrite)

Middle team, prefix mid_n55_. This is a DRAFT for the assembly team to paste over ASM_THEOREM.md lines 154-155 (the N5.5 line and its continuation).
ASM_THEOREM.md is NOT edited here. Companion to mid_n53_LEAF.md (ACCEPTED_WITH_CAVEATS). That review's caveat (2) says N5.5 stays inconsistent until it is rewritten in product form. This leaf does that rewrite.
Sources: mid_n53_LEAF (D^-1 in both forms), MID_NOB §2-3 (b-free g_B^(1) and c'), MID_DIVCERT §5, MID_L1H, MID_LEMMA1_v2.
Only a closed-form evaluation of the formulas was run (<1 s). No MORNING_RUNS entry.

## 0. What is removed, and why
- "μ = min(k₀Ω − Y₀, …)" together with "‖𝒟⁻¹‖ ≤ 1/μ". No accepted proof gives 1/μ in any norm pair. The L²→L² bound is C_f/m with C_f ≈ 2.75. The H⁻¹→H¹ norm is ≥ 1/ν = 25 (MID_L1H §3, which is PROVED).
- "‖ℬ‖ ≤ ‖∇x̄‖_∞·√N_fin". This needs a t→s embedding (H¹→L^∞ is false in 2D) or Bernstein on the tail, which is not a finite span. MID_NOB §2 replaces it with the b-free tested-row product g_B^(1).
- "‖𝒞‖ ≤ x̄ coefficients beyond M − N_x̄". No norm pair is given for it. It is replaced below by c_{L²} or c₋₁, each with its norm pair stated.
- The four-factor form ‖𝒜⁻¹‖‖ℬ‖‖𝒟⁻¹‖‖𝒞‖ is replaced by the three-factor form ‖𝒜⁻¹ℬ‖·‖𝒟⁻¹‖·‖𝒞‖. Each factor is measured with the norm of the space it acts on, so the norm on each side of a factor matches its neighbour.

## 1. The algebra (PROVED, standard)
DF(x̄) = [[𝒜, ℬ],[𝒞, 𝒟]] on X = X_P ⊕ X_Q → Y = Y_P ⊕ Y_Q. The maps are
𝒜: X_P→Y_P,  ℬ: X_Q→Y_P,  𝒞: X_P→Y_Q,  𝒟: X_Q→Y_Q.
Suppose 𝒜 and 𝒟 are invertible and
  θ := ‖𝒜⁻¹ℬ‖_{X_Q→X_P} · ‖𝒟⁻¹‖_{Y_Q→X_Q} · ‖𝒞‖_{X_P→Y_Q} < 1.
Then I − 𝒟⁻¹𝒞𝒜⁻¹ℬ is invertible on X_Q (Neumann series, since its norm is ≤ θ). So S = 𝒟 − 𝒞𝒜⁻¹ℬ is invertible, and so is DF.
Write a := ‖𝒜⁻¹‖, g := ‖𝒜⁻¹ℬ‖, d := ‖𝒟⁻¹‖, c := ‖𝒞‖. For the max-norm ‖x‖ = max(‖x_P‖, ‖x_Q‖):
  B_P = (a + g d)/(1 − θ),   B_Q = d(1 + c B_P)
(as in MID_NOB §2 and MID_DIVCERT). Norm matching requires these four conditions:
- Y_Q is the data norm in which d is proved.
- X_Q is the solution norm in which d is proved, and it is the same norm in which g is proved.
- X_P is the same norm for a, g and c.
- c lands in Y_Q.
A θ that combines factors from different Y_Q or X_Q is invalid.

Common to both forms (PROVED in MID_NOB §2): X_Q = velocity-H¹ tail norm ‖h‖_t = ‖∇u_h‖_{L²_T L²_x}. B is tested in vorticity form, and ‖ω_h‖ ≤ √2‖∇u_h‖, so
  g = g_B^(1) := max_o Σ_{i∈band} |o(A⁻¹e_i)| β_i^(1),
  β_i^(1) = (Σ_l [2‖Ū_l|∇ψ_i|‖² + ‖Ω̄_l|∇ψ_i|‖²])^{1/2}.
g is the SAME number in both forms. The two forms therefore differ only in (Y_Q, d, c).

## 2. Replacement leaf text
```
├─ N5.5 Schur closure  θ = g · d · c < 1   (three-factor product, matching norms)          [PROVED form; numbers MISSING]
│     Blocks: 𝒜 = P DF P, ℬ = P DF Q, 𝒞 = Q DF P, 𝒟 = Q DF Q; X_P = X' (a,c,d,e seminorms, b-free, MID_DIVCERT)
│     X_Q = velocity H¹ tail, ‖h‖_t = ‖∇u_h‖  (SAME in both forms)
│     g = ‖𝒜⁻¹ℬ‖_{X_Q→X_P} ≤ g_B^(1)  (tested rows, vorticity form; no Bernstein, no ‖∇x̄‖_∞)  [PROVED, MID_NOB §2]
│     Then DF⁻¹ exists and B_P = (a + g d)/(1−θ), B_Q = d(1 + c B_P).
│   ├─ N5.5-L²   Y_Q = Q L²_T L²_x (data norm of N5.3-L2)
│   │     d_{L²} = ‖𝒟⁻¹‖_{L²→‖∇·‖} ≤ √(G_s/ν)·C_f/m + 1/(2√(νG_s))       [N5.3-L2 (i)+(ii)]
│   │     c_{L²} = ‖𝒞‖_{X'→L²} ≤ Σ_{1≤|l|≤K} ( ‖Ū_l‖_∞ β_∇ + ‖W⁻¹∇Ū_l‖_{L²(D)} ) · 1,
│   │         𝒞p = Q Σ_l[(Ū_l·∇)u_p + (u_p·∇)Ū_l]  (non-divergence; |u_p| ≤ W⁻¹·a-seminorm),
│   │         β_∇ := sup_{p ∈ span P, p≠0} ‖∇u_p‖_{L²(D_R)} / ‖p‖_{X'}       [finite on the finite span:
│   │         the Bernstein/√N_fin-type factor; value MISSING]
│   │     CLOSE-L²:  θ_{L²} = g_B^(1) · d_{L²} · c_{L²} < 1
│   ├─ N5.5-H⁻¹  Y_Q = homogeneous H⁻¹, ‖f‖₋₁ = ‖A^{-1/2}Pf‖_{L²_T} (data norm of N5.3-H⁻¹)
│   │     d₋₁ = K_∇ = 1/ν + √(G_s/ν)·C_s                                      [N5.3-H⁻¹ (ii)]
│   │     c₋₁ = ‖𝒞‖_{X'→H⁻¹} ≤ c' = 2 Σ_{1≤|l|≤K} ‖W⁻¹Ū_l‖_{L²(D)}  (per unit a-seminorm),
│   │         𝒞p = Q div(Ū_l⊗u_p + u_p⊗Ū_l), div form, no derivative on p, no Bernstein   [PROVED, MID_NOB §3]
│   │     CLOSE-H⁻¹: θ₋₁ = g_B^(1) · K_∇ · c' < 1
│   │     Caveat: EVERY Q-row of 𝒞 must be in divergence form. Non-divergence rows (wall/pressure traces,
│   │     DtN rows) need their own ‖·‖₋₁ bound                                        [MISSING]
│   └─ Choice: use the form with the smaller θ. Because g is common,
│         θ_{L²} < θ₋₁  ⟺  c_{L²}/c' < K_∇/d_{L²}  (≈ 14.0 at k₀=36, 14.6 at k₀=40, 15.4 at k₀=48; INDICATIVE).
│     Split: time-only (κ_b = 1, recommended). Q = {|k| ≥ k₀}, so no spatial tail sits inside 𝒟.
│     If a spatial tail is kept in Q, d must be the joint d = min(d_Q [ASM_TAILJOINT], d_S [ASM_SCHURD]), or it must come
│     from Theorem J (MID_COER_SCHUR/MID_HW_FULL), in the SAME X_Q and Y_Q. Never use a min of per-block margins.
│     Domain: exterior proved; truncated/DtN transfer T1-T3 [PLAUSIBLE]. Fix(S): verbatim.
```

## 3. Proof notes for the two c bounds
- c_{L²}: ‖(Ū_l·∇)u_p‖_{L²} ≤ ‖Ū_l‖_∞‖∇u_p‖_{L²(D_R)} ≤ ‖Ū_l‖_∞ β_∇‖p‖_{X'}, and ‖(u_p·∇)Ū_l‖_{L²} ≤ ‖W⁻¹∇Ū_l‖_{L²}·sup W|u_p|. The time pairing is Parseval over the harmonics j = k − l with |k| ≥ k₀, followed by the triangle inequality over l. The first term is where the derivative falls on p, and it forces β_∇. X' is b-free and carries no ∇ω or ∇∇ψ, so β_∇ is finite only because span P is finite-dimensional. It is a reverse-Bernstein constant: expect growth with N and M. The √N_fin factor of round 7 is one crude upper bound for it, through coefficients. [PROVED form; value MISSING]
- c₋₁: we have ⟨div F, φ⟩ ≤ ‖F‖_{L²}‖∇φ‖, so ‖div F‖₋₁ ≤ ‖F‖_{L²}. Also ‖Ū_l⊗u_p‖_{L²} ≤ ‖W⁻¹Ū_l‖_{L²}·sup W|u_p|. The homogeneous H⁻¹ is exactly the dual of ‖∇·‖ (MID_L1H §5 limitation), so it matches K_∇. [PROVED, MID_NOB §3]
- Both c bounds use only the a-seminorm of p, so a, g and c share the same X_P = X'. ✓

## 4. Indicative numbers
Inputs are those of mid_n53_LEAF: ν=0.04, a=1.18, G=3.2, G_s=2.83, Ω=0.3825. These are NOT orbit sups.

| k₀ | m | d_{L²} | K_∇ = d₋₁ | K_∇/d_{L²} |
|---|---|---|---|---|
| 35 | 0.262 | 89.8 | 1247 | 13.9 |
| 36 | 0.645 | 37.4 | 525 | 14.0 |
| 38 | 1.410 | 17.9 | 257 | 14.3 |
| 40 | 2.175 | 12.1 | 177 | 14.6 |
| 45 | 4.087 | 7.15 | 108 | 15.1 |
| 48 | 5.235 | 5.91 | 91.0 | 15.4 |

The d_{L²} column equals column (ii) of mid_n53_LEAF. Reading the table:
- L² wins if the span's reverse-Bernstein factor satisfies roughly ‖Ū‖_∞β_∇ ≲ 14·2‖W⁻¹Ū‖_{L²}.
- With β_∇ likely O(N) or O(M) at N, M ~ 30-50, H⁻¹ is the expected winner. It avoids β_∇ entirely, but it needs the divergence-form caveat. ESTIMATE, not proved.
- The deciding numbers are g_B^(1), c', β_∇ and ‖Ū_l‖. They all need x̄ and the LU, which are MISSING.

## 5. What remains
1. The values of g_B^(1), c', c_{L²} (β_∇) and a need x̄ and the finite LU (forward team).
2. H⁻¹ route: ‖·‖₋₁ bounds for the non-divergence Q-rows of 𝒞 (traces, DtN).
3. Orbit sups a, G, G_s → k₀, d (tail_).
4. T1-T3 DtN transfer is PLAUSIBLE, and d inherits that status.
5. The Z2 mixed pieces (MID_NOB §4) must use this same X_Q (‖∇u‖). They already do.
