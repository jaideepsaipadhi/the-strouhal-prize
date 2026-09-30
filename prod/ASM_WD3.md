# asm-wres-d3-restate (asm_wd3_) — D3_EXTERIOR and GALDI_B restated with the smoothed capped weight
Pure math. Only asm_wd3_consts.py was run: 1-D sup evaluations, under 1 s. No MORNING_RUNS entry.
Weight (ASM_WNORM): Ŵ² = (1+r)(1+s(t)), with s(t) = h·tanh(t/h), t = r − x₁ ≥ 0, h = 1. ℓ := log Ŵ. The domain is r ≥ 1.
Norms (ASM_YNORM/ASM_WNORM table). X̂: Ŵ|∇ψ|, Ŵ²|∇ω|, |k|Ŵ³|ω_k| (k≠0), Ŵ|ω₀|. [v51, final_proof 205 §4 / 213 §3: k = 0 rows now UNCAPPED W: e = sup W|ω₀|, a₀^W = sup_{r≤R₀} W|∇ψ₀| (C_u^W ≈ 61 IND at R₀ = 200); k ≠ 0 keep Ŵ. Conversion lemma for traces delivered capped: sup W/Ŵ = sup √((1+t)/(1+tanh t)) ≤ 6.47 on the line x = R₀, |y| ≤ R₀ (t ≤ R₀(√2−1)), ≤ 14.16 on the ring r = R₀ (t ≤ 2R₀); asm_wd3_consts.py.] Ŷ: Ŵ³ on ω-rows (k≠0), Ŵ² on the k=0 flux row, Ŵ on ψ/velocity rows, and DtN rows at Ŵ(R,θ)^q.

## 1. Weight calculus. PROVED, constants hand-checked; the sups come from asm_wd3_consts.py
(W1) Ŵ ≤ W, because s(t) ≤ min(t,h) ≤ t. So ‖·‖_{X̂} ≤ ‖·‖_{X_W} and ‖·‖_{Ŷ} ≤ ‖·‖_{Y_W}, with the same powers.
     Consequence: every OUTPUT bound or SIZE bound of the form W^q|f| ≤ C carries over as Ŵ^q|f| ≤ C with the same constant.
     Only the INPUT hypotheses (v ∈ X_W, data ∈ Y_W) have to be re-derived. They are weaker under Ŵ off the wake.
(W2) Wake equivalence. W²/Ŵ² = (1+t)/(1+s(t)), which is ≤ 1.1354 for t ≤ 1. It is 1+2.6e-6 at t = ν/2 = 0.02 and 1+2.1e-5 at t = ν = 0.04.
     Every wake-localised quantity has t = O(ν) (x₂ ~ √(νr) gives t ≈ x₂²/2r ≈ ν/2), so W and Ŵ agree there to 1e-5.
     The exponential tail e^{−βt} (β ≈ 1/(2ν) = 12.5) beyond t = 1 is killed: e^{−12.5} = 3.7e-6.
(W3) Peetre inequality. Ŵ(x)²/Ŵ(y)² ≤ (1+|x−y|)(1+min(h, 2|x−y|)) ≤ 2(1+|x−y|).
     Proof: (1+r_x)/(1+r_y) ≤ 1+|x−y|. Also |∇t| ≤ 2 and s is 1-Lipschitz, so |s(t_x)−s(t_y)| ≤ min(h, 2|x−y|), and 1+s ≥ 1.
     For W the analogue is (1+|x−y|)(1+2|x−y|). The Ŵ factor is pointwise ≤ the W factor, and of half the polynomial order.
     Consequence (weighted Young): ‖Ŵ^q (K * Ŵ^{−q} g)‖_∞ ≤ M̂_q(K)‖g‖_∞, where M̂_q(K) = ∫ [(1+|z|)(1+min(h,2|z|))]^{q/2}|K(z)| dz ≤ M_q^W(K).
     So every convolution constant in GALDI_B Lemma 2 ("weights are free", C(λ,ρ)) and in D3 (d) is NO LARGER under Ŵ.
(W4) Derivatives of ℓ. Use ∇t = x/r − e₁, |∇t|² = 2t/r, Δt = 1/r, e₁·∇t = −t/r, g := log(1+s).
     Constants: A1 = sup g'(t)√(2t) = 0.5557; A2 = sup t g'(t) = 0.2785; G = sup|2t g'' + g'| = 1 (at t → 0); G2 = sup 2t g'² = 0.3088.
     |∇ℓ|      ≤ ½[1/(1+r) + 0.556 r^{−1/2}]   (≤ 0.528 at r = 1; ≤ 0.0328 at r = 100)
     |∇ℓ|²     ≤ 0.28/r
     |e₁·∇ℓ|   ≤ ½[1/(1+r) + 0.279/r] ≤ 0.64/r
     |Δℓ|      ≤ ½[1/(r(1+r)²) + 1/r] ≤ 0.625/r
     This sharpens ASM_WNORM's global bound 1.34, and shows that every commutator decays in r.

## 2. Commutator lemma: conjugation by Ŵ^p. PROVED
L = λ + U·∇ − νΔ with λ = ikΩ. The weight is time-independent, so it commutes with ∂_τ. Then
  Ŵ^p L Ŵ^{−p} = L + 2νp∇ℓ·∇ + c_p,   c_p = −νp²|∇ℓ|² + νpΔℓ − p U·∇ℓ,
i.e. the drift changes to U + 2νp∇ℓ. With U = e₁ + w:
  |2νp∇ℓ| ≤ νp[1/(1+r) + 0.556 r^{−1/2}]
  |c_p| ≤ (0.28νp² + 0.625νp + 0.64p)/r + p|w||∇ℓ|.
At ν = 2/Re = 0.04:
  |c_3| ≤ 2.10/r + 3|w||∇ℓ|;  |c_2| ≤ 1.375/r + 2|w||∇ℓ|;  |c_1| ≤ 0.676/r + |w||∇ℓ|.
  Drift correction for p = 3: ≤ 0.063 at r = 1 and ≤ 0.0039 at r = 100.
For r ≥ R = 100, using |w| ≤ C_U W⁻¹ ≤ C_U/√101:
  |c_3| ≤ 0.021 + 0.0098·C_U.
ψ-rows (Poisson): Ŵ Δ Ŵ⁻¹ = Δ − 2∇ℓ·∇ + (|∇ℓ|² − Δℓ). The zeroth-order term is ≤ 0.905/r.
Gradient component: Ŵ²|∇ζ| ≤ |∇(Ŵ²ζ)| + 2|∇ℓ|Ŵ²|ζ| ≤ |∇(Ŵ²ζ)| + 2|∇ℓ|(1+r)^{−1/2}·d/|k|.
  At r ≥ 100 the extra term is ≤ 6.5e-3·d/|k|.
Local parabolic regularity on boxes of radius ρ = √(νr): the weight varies by at most exp(qρ sup_{B}|∇ℓ|).
  At r = 100: ρ = 2, and the factor is ≤ e^{0.066q}, i.e. 1.22 for q = 3.
  These are the only "extra" terms that differentiating the weight produces. All are bounded, and all are O(r^{−1/2}) or smaller in the exterior.

## 3. D3 exterior lemma restated (Ŵ version)
Claim: η̂(R) := ‖T_R⁻¹Δ_R‖_{X̂→X̂} ≤ Ĉ_k(1+b̂(R))R^{−1/2}, with Ĉ_k ≤ C_k·κ̂ and κ̂ ≤ 1.22·1.1354^{3/2}·(1+2|c_3|,drift terms) = O(1) explicit, for k ≥ 1.
Status: EXACTLY AS STRONG AS THE ORIGINAL, and no stronger. The original steps (b)–(d) are heuristic (the constants C_k were never evaluated), and D3-q measured failure for k = 0.
Step changes when v ∈ X̂ instead of X_W:
 (a) Sizes. Here |v| ≤ Ŵ⁻¹ ≤ (1+r)^{−1/2}, |∇ζ| ≤ Ŵ⁻² ≤ (1+r)⁻¹, and |ζ_k| ≤ Ŵ⁻³/|k|.
   Wake: identical to W by (W2).
   Off-wake: Ŵ³|w||∇ζ| ≤ C_U Ŵ/W ≤ C_U√((1+h)/(1+t)) → 0 as t grows; with |w| ≲ 1/r this is ≲ R^{−1/2}. The original had R⁻¹. It still decays.
   (v·∇)ω_U off-wake: exponentially small, e^{−βt}, t ≳ 1.
 (b) Feedback shell. The geometry is weight-free. The final weighting uses Ŵ³ ≍ R^{3/2} near the axis (the same as W) and ≤ (2(1+R))^{3/2} upstream (smaller than W³).
   Peetre (W3) for pairs at distance O(ν) gives a factor ≤ (2(1+ν))^{3/2}, crude. Rate R^{−1/2}: unchanged.
 (c) Dipole/elliptic feedback. For k ≥ 1, E is exponentially local, so the off-wake δζ ≲ r⁻² and the induced velocity inside is O(R⁻¹).
   The ψ/velocity DtN row is weighted by Ŵ(R) ≤ √(2(1+R)), which gives O(R^{−1/2}). Same rate.
 (d) Exterior output. ‖Eg‖_{X̂} ≤ M̂_q(K_λ)·(weighted size of g), with M̂_q ≤ M_q^W by (W3).
   HONEST GAP, independent of the cap: in the wake, Ŵ|w| = W|w|(1+O(t³)) → O(|F|/√(4πν)), which is not small. So the pointwise Ŷ-size of g in the wake is O(C_U).
   The R^{−1/2} in (d) rests on the thin-wake averaging argument. That argument was stated in D3 but never quantified.
   The cap neither creates nor removes this gap.
 k = 0: X̂ has e = Ŵ|ω₀| and a Ŵ² flux row. D3-q shows the k = 0 cut-off error is non-transparency of the far-field row (weight-independent). The restatement does not touch that; it remains OPEN (exact steady Oseen DtN needed).
 No new kernel from the weaker space. If ψ is harmonic in r > 1, ψ(1) = 0, and Ŵ|∇ψ| is bounded, then |∇ψ| ≤ C r^{−1/2}, so ψ = O(r^{1/2}).
   Then the Laurent coefficients r^n (n ≥ 1) vanish and ψ = a·log r. This is the same as under W; circulation is handled as before (Kelvin for k ≠ 0).

## 4. GALDI_B restated (Ŵ version)
 Lemma 1 (L² energy localisation): weight-free. Unchanged.
 Lemma 2 ("weights are free"): holds for Ŵ with constant M̂_q(∇K_λ) ≤ M_q^W, by (W3). PROVED given the kernel bound of GALDI_B Step 1.
 Space independence (X̂-eigenfunctions are L² ones). An X̂ solution has |v| ≤ (1+r)^{−1/2}. That is a better starting point than "v ≲ 1" in the Lemma 2′ bootstrap chain (v ≲ 1 → ζ ≲ r⁻¹ → v ≲ r^{−1/2}log r → ζ ≲ r^{−3/2}log r → v ≲ W⁻¹).
   Also v → 0, so Kelvin still gives Γ = 0 for λ ≠ 0.
   The bootstrap therefore lands in X_W ⊂ X̂, and the eigenvalue/Jordan-chain counts are the SAME in X̂, X_W and L². The Theorem A / B3 non-resonance count is unchanged. PROVED modulo the same B1 inputs as the original.
 Lemma 2′ with Ŷ data (|g| ≲ Ŵ⁻² ~ r⁻¹ off-wake). The bootstrap terminates at |v| ≲ Ŵ⁻¹.
   Biot–Savart: ζ ~ r^{−3/2} gives v ~ r^{−1/2} (Riesz potential I₁, 1 < 3/2 < 2), which is ≍ Ŵ⁻¹. PROVED at the same level as the original.
 Lemma V (max principle for ω_U): weight-free, so it gives Ŵ|ω_U| ≤ W|ω_U| ≤ C(1+r)e^{−βt}. The needed constants are unchanged.
 λ = 0 (G2, Stokes/Oseen): no transfer, as in the original. The cap does not help or hurt.

## Verified vs estimated
PROVED: (W1)–(W4), the commutator formula and its bounds, the Peetre/Young monotonicity (Ŵ constants ≤ W constants), the Lemma 2 / space-independence transfer, and the harmonic-kernel lemma.
NUMERIC (sup evaluations, asm_wd3_consts.py): A1 = 0.5557, A2 = 0.2785, G = 1.000, G2 = 0.3088, wake ratio 1.1354.
ESTIMATED/HEURISTIC: the D3 rate R^{−1/2}, carried over unchanged. Ĉ_k and M̂_q(K_λ) have NOT been evaluated (a K_λ quadrature, i.e. the existing D3-q item).
OPEN, and not weight-related: k = 0 far-field-row transparency (D3-q); the wake O(|F|) criticality in step (d); B1 inputs (V1/V2).
Remaining: evaluate M̂_q(K_λ) and Ĉ_k inside D3-q with Ŵ and h = 1. Nothing here justifies a MORNING_RUNS entry: the quadrature alone does not close D3, because of the k = 0 gap.
