# ASM_OMCOL — DtN-row part of the Ω-column (Lemma 2 of ASM_NORM), item asm-norm-dtn-omcol (prefix asm_omcol_)
Pure mathematics. The only run was asm_omcol_consts.py, a closed-form evaluation (<1 s). No MORNING_RUNS entry: no small computation would certainly close the remaining gap (Lemma D, §4). Directive (from the user, to all 15): hand over computation only when absolutely sure, with the referee's agreement, that the small computation closes the gap.
Notation follows ASM_YNORM, ASM_NORM_RB, ASM_DTNOM and ASM_DTNL1: ν=0.04, capped Ŵ (h=1), w_Ω=1, ρ=1 (ASM_THM_RHO), ḡ_k = ω̄_k(R,·), t_k = sup_θ Ŵ³|ḡ_k|, so Σ_{k≠0}ρ^{|k|}|k|t_k ≤ d(x̄) (trace fact).
Scope. The Ω-column is a fixed vector: D_ΩF(x̄) = (interior part, which is PROVED in ASM_NORM Lemma 2 as ≤ d(x̄)) + (Y4: ∂_ΩΛ_k(Ω̄)ḡ_k) + (Y5: ∂_ΩM_k(Ω̄)ḡ_k), k≠0. The Laplace DtN Λ^Lap and the k=0 rows do not depend on Ω, so they contribute 0.

## 1. Result
  ‖D_ΩF(x̄)‖_Y ≤ (1 + Ĉ′ + m̂_t)·d(x̄) + m̂_L·[ b(x̄)/(1+R) + (1+R)^{-3/2}‖F(x̄)‖_Y ]
- Ĉ′ = 1.39e4 (R=100) or 2.78e4 (R=200): Λ-part. PROVED (reuse of ASM_DTNL1).
- m̂_t = 1.44e6 (R=100) or 5.79e6 (R=200), and m̂_L = 15.0 or 20.9: M-part. PROVED given Lemma D (§4). The numbers are closed-form evaluations, rounded upward, with Ω ≥ 0.44 on the ball.
- The m₁ requested by ASM_YNORM, restricted to the column (the direction x̄), is therefore reduced to the leaves d(x̄) and b(x̄) (the k≠0 b of ASM_NORM_RB) plus ‖F(x̄)‖_Y. The last is negligible, at a factor ≤1e-3·m̂_L.
- This is NOT an operator bound for m₁ or m₂ in Lip. The same proof gives the operator bound M̂′_k ≤ |k|(m̂_t + m̂_L·Λ-norm), but it needs sup|Λ_k g|, which is not controlled for general g (see §5).

## 2. Λ-part (Y4), PROVED
Ŵ³|∂_ΩΛ_k ḡ_k| ≤ Ĉ′|k|t_k (ASM_DTNL1 Thm, valid for all real Ω and all k≠0). Summing with ρ^{|k|} gives ≤ Ĉ′d(x̄).

## 3. M-part (Y5): multipole reduction, PROVED given Lemma D
Representation (ASM_DTNOM §5): ∂_ΩM_kḡ(θ) = ∫_{|y|>R} P(x_θ,y) w₁(y) dy, where P = (|y|²−R²)/(2πR|x−y|²), (ikΩ+L₀)w₁ = −ikω, w₁|_R = 0, and ω = ω_k[ḡ].
Barriers (ASM_DTNL1): |ω| ≤ cE and |w₁| ≤ V₁ = (|k|c/2)m(p+τ)E, with E = e^{βs}, c = t_k(1+R)^{-3/2} (exact: max_u e^{βRu}/Ŵ³(u) = (1+R)^{-3/2}), and |∂_rw₁(R)| ≤ Λ₁ := (|k|c/2)μ(2R+τ).
The Kato bound V₁ grows like x₁ on the wake, so ∫P V₁ = ∞ (the ASM_DTNOM obstruction). It is bypassed as follows.
(a) Poisson series (exact): P = (2πR)^{-1}[1 + 2Σ_{n≥1}(R/ρ)^n cos n(θ−φ)], with y = ρe^{iφ}. Split P = P_{≤2} + P_{>2}. Summing the geometric tail with |1−(R/ρ)e^{iα}| = |x−y|/ρ gives
  |P_{>2}(x,y)| ≤ R²/(π ρ²|x−y|).   [PROVED]
This is integrable against V₁: in the wake, ∫ x·x^{1/2}·x^{-3} dx < ∞.
(b) The low modes are harmonic moments. With z = y₁+iy₂,
  ∫P_{≤2}w₁ = (2πR)^{-1}[A₀ + Σ_{n=1,2}R^n(e^{inθ}A_n + e^{-inθ}Ã_n)],  A_n = ∫w₁z^{-n}, Ã_n = ∫w₁z̄^{-n}.
(c) Moment identity. Let h be harmonic in r>R with h = z^{-n} or z̄^{-n}, so ∂₁h_n = −n h_{n+1}. If (ikΩ+L₀)u = f, then Green's formula (boundary terms at ∞ vanish by Lemma D) gives
  ikΩ∫u h_n + n∫u h_{n+1} = ∫f h_n + β_R[u,h_n],  β_R[u,h] = R∮[u h cosθ − ν(∂_ru·h − u∂_rh)]dθ.
The n=0 case is closed: ∫u = (∫f + β_R[u,1])/(ikΩ). Only the n=3 moments are needed as input, and Kato gives them:
  |A₃| ≤ ∫V₁ρ^{-3},  |B₃| ≤ ∫cEρ^{-3}   (B_n = ∫ω z^{-n}).
The recursion runs B₃→B₂→B₁, then B₀; A₃→A₂→A₁, then A₀ (f = −ikω for w₁, f = 0 for ω).
(d) Boundary data. β_R[w₁,h_n] uses only ∂_rw₁ = ∂_ΩΛ_kḡ, which is bounded by Λ₁. β_R[ω,h_n] uses ḡ and λ₀ = Λ_kḡ. At x̄ the Y4 row gives λ₀ = ∂_rω̄_k(R) − r_k, with r_k the DtN residual. Hence
  sup|λ₀| ≤ Ŵ(R)^{-2}·sup Ŵ²|∇ω̄_k| + sup|r_k| ≤ ρ^{-|k|}[b_k/(1+R) + (1+R)^{-3/2}‖F(x̄)‖_{Y4,k}].
This is why the column (but not the Lip operator) closes.
(e) Integrals, in closed form. Near region R<ρ<2R: m ≤ μ(ρ−R) ≤ μ|x−y|. Far region ρ≥2R: |x−y| ≥ ρ/2, and ∫e^{−βρ(1−cosφ)}dφ ≤ π^{3/2}(2βρ)^{-1/2} (from 1−cosφ ≥ 2φ²/π²). All terms are elementary. The code is asm_omcol_consts.py.
(f) k-dependence. The t-part is ≤ |k|m̂_t t_k: Λ₁ and V₁ carry |k|, and every 1/(ikΩ) divides out one |k|. The λ₀-part is ≤ m̂_L sup|λ₀| with no |k| (worst case |k|=1). With output weight Ŵ(R) ≤ √(2(1+R)) and a sum over ρ^{|k|}, this gives §1.
Breakdown at R=100 (per unit t_k): tail |P_{>2}| term = 1.01e5, low modes = 3.6, output factor 14.2. The tail near-ring term dominates. It is the same μ(2R+τ) Kato slope as Ĉ′, times a geometric factor R.

## 4. Lemma D (ARGUED, not written in full): decay at infinity
Needed: for u ∈ {ω_k[ḡ], w₁}, ρ₀∮_{ρ₀}(|u|+|∇u|)ρ₀dφ → 0 along a sequence ρ₀→∞. This is used for the Green identities with h=1 and h=z^{-n}, and for the Poisson representation.
Kato alone is insufficient, because V₁ ~ x₁ on the wake. Argument: a weighted energy identity with weight e^{2εx₁}. Take the real and imaginary parts of ⟨(ikΩ+L₀)u, u e^{2εx₁}⟩:
  ν‖∇u‖² = (ε+2νε²)‖u‖² + Re⟨f,u⟩ + bdry,   |k|Ω‖u‖² ≤ (1+2νε)‖∇u‖‖u‖ + |⟨f,u⟩| + bdry.
So for (1+2νε)²(ε+2νε²) < νk²Ω² (the dispersive rate ≈ νk²Ω²), ‖u‖_{L²(e^{2εx₁})} and ‖∇u‖ are bounded by the r=R data. Upstream, Kato gives e^{βs} decay. Together these give polynomially weighted L² bounds for u and ∇u, and a Fubini sequence ρ₀ then gives the limit. The gap is the a priori membership of the decaying solution in the weighted class (a standard cutoff/approximation argument, not written out). ASM_DTNOM §0 and §5 already need the same fact.

## 5. What this does NOT give, and what remains
- The operator constants m₁ and m₂ for Lip in ASM_YNORM: the λ₀ = Λ_kg term needs sup|Λ_kg| ≲ ‖g‖_{Ŵ³}. Λ_k itself (not ∂_Ω) is not bounded in L^∞, because it is first order. Options: (i) put a C^{1,α} trace term in the X-norm; (ii) use the same x̄-trick for the Lipschitz direction (for x in the ball, λ₀(x) = ∂_rω_k − row residual, which is controlled by b(x) ≤ b(x̄)+r). Option (ii) looks sufficient and is recommended for a follow-up item. m₂ is the same computation with w₂ (ASM_DTNOM §4 barrier) in place of w₁. MISSING.
- Size: m̂_t ~ 1e6 is the Kato/MP artifact (as for Ĉ′). With w_Ω = 1 the Ω-column is ~1.4e6·d(x̄). The indicative d(x̄) ~ 2·4.6e-3 gives ~1.3e4 (INDICATIVE only). This enters ‖A‖ only through DF(x̄)^{-1}, so it is not a Z₂ factor directly, but it adds to the "DtN rows must be down-weighted" design issue (ASM_DTNL1 §3).
- Lemma D in full.
| piece | status |
|---|---|
| Λ-part ≤ Ĉ′d(x̄) | PROVED (ASM_DTNL1) |
| Poisson tail bound, harmonic-moment recursion, λ₀ via Y4 row at x̄ | PROVED |
| m̂_t=1.44e6, m̂_L=15.0 (R=100); 5.79e6, 20.9 (R=200) | closed-form, PROVED given Lemma D |
| Lemma D (weighted-energy decay) | ARGUED |
| operator m₁, m₂ for Lip | MISSING; route in §5 |
