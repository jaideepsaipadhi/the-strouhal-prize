# ASM_GREC — reconcile Lemma-1 G≈2.6 with round-6 |∇Ω̄|≈45; split constants G_c, G_h (asm-G-reconcile)
This is pure math. The only computation was evaluating closed formulas (<1 s).

## 1. Reconciliation (PROVED: a norm-type statement, not a numerical coincidence)
- Lemma 1 works in VELOCITY L². Its stretching term is ⟨(q·∇)U, q⟩ = ⟨S_U q, q⟩, with S_U = sym∇U. Pointwise, |⟨S_U q,q⟩| ≤ G_s|q|², where G_s = sup max(0,−λ_min S_U) (~2.6–3.2, 1/time). This G has nothing to do with |∇Ω̄|.
- Round 6 works in VORTICITY L² (ζ = curl q). Its term is ⟨BS(ζ)·∇Ω̄, ζ⟩ ≤ ‖∇Ω̄‖_∞‖BSζ‖‖ζ‖. It is ≤ (|∇Ω̄|_∞/k)‖ζ‖² only on spatial modes |k| ≥ k, because ‖BSζ‖ ≤ ‖ζ‖/k there. So the effective constant is G^ζ(k) = |∇Ω̄|/k (1/time).
- The two constants are therefore the same stretching measured in two different norms. Magnitudes (INDICATIVE): G^ζ = 45/k gives 3.0, 2.05 and 1.5 at k = 15, 22 and 30, against G_s ≈ 2.6. They are equal near k ≈ 17. Wall check: |∇Ω̄| ≈ ω_wall/δ_BL ≈ 2G_s/δ ≈ 6/0.13 ≈ 45, which is consistent. The velocity-form H4 gives κ = G_s/(νk²) = 0.29 at k=15. The vorticity-form H4 gives κ_ζ = |∇Ω̄|/(νk³) = 0.33. The two agree.
- CONSEQUENCE / ERROR in ASM_TAILJOINT "Refinement": it plugs G_h ≈ |∇Ω̄|/k_min (a vorticity-norm constant) into a velocity-norm energy inequality, next to G and G_c in velocity norm. That is a norm mismatch. The units agree, but the norms do not. The formula as written is not valid.

## 2. Split constants in one norm (velocity L², consistent with Lemma 1 and TAILJOINT)
Decompose S_U(τ) = S̄ + S_osc (time mean + oscillation). By H0, S̄ preserves the harmonic k, so ⟨S̄ q_t, q_sp⟩ = 0 over a period. [PROVED]
  S(q) = ⟨S q_t,q_t⟩ + 2⟨S_osc q_t,q_sp⟩ + ⟨S q_sp,q_sp⟩ ≤ G x² + 2G_c xy + G_h y²,
  with G = G_s, G_c = sup_{τ,x}|S_osc|_op, and G_h = sup over Q_sp of ⟨Sq,q⟩/‖q‖² ≤ G_s.  [PROVED]
- G_h: in velocity form, multiplication by a smooth S does not gain from high spatial frequency, because ⟨Sq,q⟩ = ∫S|q|² has no 1/k. So the honest bound is G_h = G_s. It can improve only by localisation, i.e. if the high-m modes carry no mass where −λ_min S is maximal. That is unproved.
- G_c: INDICATIVE 1.42 (the s_c of SHARP_T1/FF_CONSTANTS, i.e. the oscillating-strain sup). A rigorous value is MISSING. It is a single field sup of the orbit's oscillating strain.
- LEMMA (PROVED): in velocity form with G_h = G, the split never beats the unsplit TAILJOINT bound. The reason is that the pointwise bound ⟨Sq,q⟩ ≤ G|q|² already absorbs the cross term at zero cost. Explicitly, s = [G_c+√(G_c²+G D)]/D ≥ √(G/D) = s₀, with D = νk_min²−G. The split can gain only when a bound G_h < G has been proved, and then only if G − G_h is large enough to offset G_c.

Numbers (INDICATIVE; ν=0.04, G=2.624, Y₀=12.8, Ω=0.38249; margin k₀Ω − Y₀√(1+s²) at k₀=36/48):
| k_min | s₀ (unsplit) | margin | s (G_c=1.42) | margin |
|---|---|---|---|---|
| 15 | 0.642 | −1.44 / 3.15 | 0.902 | −3.47 / 1.12 |
| 22 | 0.396 | 0.00 / 4.59 | 0.490 | −0.48 / 4.11 |
| 30 | 0.280 | 0.48 / 5.07 | 0.326 | 0.31 / 4.90 |

## 3. Where a real gain lives (route, ARGUED)
The gain belongs to a HYBRID norm: Q_t in velocity L², where Lemma 1 needs BS bounded on low modes, and Q_sp in vorticity L², where G_h^ζ = |∇Ω̄|/k_min, or rigorously the r-uniform κ_w = 4A/(ν(M+1)((M+1)²−25/4)) of ASM_H4EXT. The cross term then reads ⟨BS(ζ_sp)·∇Ω̄_osc, ζ_t⟩-type terms and needs a mixed constant G_c^mix ≤ ‖∇Ω̄_osc‖_∞/k_min, measured with ‖ζ_t‖ ≤ ‖∇q_t‖. The ‖∇q_t‖ factor is controlled by (E′), not by x, so the TAILJOINT quadratic changes form. This is the remaining math, and it is MISSING.

## Status
- PROVED: the reconciliation (norm-type); the split in velocity norm; the no-gain lemma; the identification of the TAILJOINT refinement's norm mismatch.
- INDICATIVE: every number.
- MISSING: a rigorous G_s, G_c (sup of the oscillating strain) and A; the hybrid-norm cross estimate.
- Recommendation: keep the UNSPLIT ASM_TAILJOINT with G = G_s, and use k₀ ≥ 48.
- No MORNING_RUNS entry: no computation is certain to close a gap. A field-sup evaluation of G_c would give only an indicative number, since the orbit is not certified.
