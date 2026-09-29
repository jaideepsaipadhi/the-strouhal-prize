# mid_bmir_MIRROR — B-side (P<-Q, r>R) mirror bound b̂_E under Keep (item mid-vtrace-Bmirror, prefix mid_bmir_)
Pure mathematics. The only run is mid_bmir_consts.py, a <1 s floating closed-form evaluation. No MORNING_RUNS entry.
Builds on: mid_ntx_EXTERIOR (Thm X), mid_vtrace_TRACE (Lemma D/E, Thm V, §5 Cut/Keep), MID_NORMTRANSFER (Thm B, tail norm W_Q).
Closes: "B-side (P<-Q) r>R mirror bound under Keep MISSING" (mid_vtrace §6; referee caveat 5).

## 0. What the mirror is
Under Keep, the true exterior equation for a P harmonic k (k0-K <= |k| < k0, tau := |k|Ω, ν = 0.04) is
  L_k ω := ikΩω − νΔω + ∂₁ω = ∇·F_k in E = {r>R},  F_k := −Σ_{j≠0,|j|<=K} (ū_j ω_{q,k−j} + ω̄_j u_{q,k−j})
(both terms are divergence form, since J(ψ̄_j,ω_q) = ∇·(ω_q ū_j) and u_q·∇ω̄_j = ∇·(ω̄_j u_q), with ū_j, u_q div-free).
The certified P operator (Oseen DtN about e1 at r = R) drops F_k. Its P<-P part is Δ_R (η_ext restricted to P×P, per mid_vtrace §5).
Its P<-Q part is B_E, bounded here. By linearity, the exterior P field is (trace-driven part: Thm X + Thm V) + (ω^f, ψ^f), where
  L_k ω^f = ∇·F_k, ω^f ∈ H¹₀(E);  −Δψ^f = ω^f, ψ^f ∈ D^{1,2}_0(E).
The trace-driven part is untouched by q, so Thm X/V are not re-used as bounds on B_E. They enter only in the E-E corner (§4).
(ω^f,ψ^f) feed the interior only through the two DtN transmission rows at r = R (conormal fluxes, §3).
Tail input, as in Thm B, in L² only (no extension constant): ‖F_k‖_{L²(E)} <= (A_u^E + A_ω^E)·‖q‖_W, where
A_u^E = Σ_j ‖ū_j‖_{∞,E}, A_ω^E = Σ_j ‖ω̄_j‖_{∞,E}, and ‖q‖_W >= max(‖u_q‖,‖ω_q‖) per harmonic (normalised time L²).
Under harmonic continuation of x̄ (Thm X(e)): A_ω^E = 0 and A_u^E <= A_u.

## 1. Lemma E_f (forced energy estimate, zero trace) [PROVED]
Let a = ‖ω^f‖, b = ‖∇ω^f‖ (L²(E)). Test the weak form with ω^f itself:
ikΩa² + νb² + ∫∂₁ω^f ω̄^f = −∫F·∇ω̄^f.
 Re: Re∫∂₁ω^f ω̄^f = 0 (H¹₀), so νb² <= ‖F‖b, i.e. **b <= ‖F‖/ν**.
 Im: τa² <= ‖F‖b + ab <= ‖F‖b + (τ/2)a² + b²/(2τ). Hence a² <= (2/τ)(‖F‖²/ν + ‖F‖²/(2τν²)), i.e.
 **a <= s‖F‖, s := √(2γ/(τν)), γ = 1 + 1/(2ντ)** (the same γ as Lemma E). ∎
Existence/uniqueness: the form is coercive on H¹₀(E) in the norm ν b² + τ a² combination above (Lax–Milgram for the
rotated form e^{-iπ/4}(...) or directly by the a priori bound plus Fredholm on bounded truncations). Uniqueness is Lemma E with g = 0.

## 2. Lemma D_f (weight-free Biot–Savart) [PROVED]
ikΩω^f = ∇·(ν∇ω^f − e₁ω^f + F). Test with ψ^f ∈ D^{1,2}_0(E) (zero trace, so no boundary term):
‖∇ψ^f‖² = ∫ω^f ψ̄^f <= τ⁻¹(νb + a + ‖F‖)‖∇ψ^f‖. So
**‖u^f‖_{L²(E)} = ‖∇ψ^f‖ <= C_ψ ‖F‖, C_ψ := (2 + s)/τ.** ∎

## 3. Theorem M (the mirror b̂_E) [PROVED]
Transmission rows in weak (conormal) form: the whole-domain weak formulation glues interior and exterior through the
full conormal (ν∇ω − e₁ω + F)·n and through ∂_nψ. For a test trace g(θ) on r = R, take the lifting ℓ = χ(r)g, χ = (1−(r−R)/L)_+.
The defects that B_E puts into the two DtN rows are the functionals
 Φ(g) := ∫_E [ikΩω^f ℓ̄ + (ν∇ω^f − e₁ω^f + F)·∇ℓ̄],   Ψ(g) := ∫_E [∇ψ^f·∇ℓ̄ − ω^f ℓ̄].
They are independent of L and χ (the difference of two liftings is in H¹₀, where the equation gives 0), so any L may be used.
With Lemma E's exact lifting norms ‖ℓ‖ = G0√(RL/3+L²/12), ‖∇ℓ‖ <= G0√(R/L+1/2) + G1√(L/(3R)) (G0 = ‖g‖, G1 = ‖g_θ‖ in L²(dθ)):
 **|Φ(g)| <= ‖F_k‖·[τ s‖ℓ‖ + (2+s)‖∇ℓ‖] =: ‖F_k‖·(K_ω⁰ G0 + K_ω¹ G1),**
 **|Ψ(g)| <= ‖F_k‖·[C_ψ‖∇ℓ‖ + s‖ℓ‖] =: ‖F_k‖·(K_ψ⁰ G0 + K_ψ¹ G1).**
The exterior P-field increment is bounded in the SAME V-norm as Thm C/X/V:
 **‖u^f_k‖_{L²(E)} <= C_ψ(A_u^E + A_ω^E)‖q‖_W,  ‖ω^f_k‖ <= s(·),  ‖∇ω^f_k‖ <= ν⁻¹(·).**
Summed with the ℓ¹_ρ time weights over the nonzero P rows k0−K <= |k| < k0 (the same bookkeeping as Thm B):
 **b̂_E <= (A_u^E + A_ω^E) · Σ_{k0−K<=|k|<k0} ρ_t^{|k|} · max(K_ω(k), K_ψ(k))-in-the-chosen-trace-norm,**
and, for the E-exterior-block (V-energy) column, b̂_E^V <= 2K ρ_t^{k0−1}(A_u^E + A_ω^E) sup_k C_ψ(k).
The sup over k is taken EXPLICITLY over the K values (there is no monotonicity claim: τ s grows in τ, per the vtrace referee caveat 1).
Trace norm conversion (as in mid_ntx §2(c,d)): for a coefficient row e^{imφ}, G0 <= √(2π) and G1 <= √(2π)(δ_R(2−δ_R))^{−1/4}|m|.
With the Gram-dual (Hilbert) P norm (accepted Bessel constant 1) the defect enters once. With a row-ℓ¹ norm it costs
Σ_{|m|<=M} (K⁰ + K¹|m|...) ~ (2M+1)K⁰, which is the same mode-count penalty that MID_NORMTRANSFER §5 flags.

## 4. Keep is now complete (bookkeeping) [PROVED logic]
Blocks under Keep: P×P r>R → Δ_R/η_ext (P-block Neumann). Q<-P r>R → ĉ_E (Thm X + Thm V). P<-Q r>R → b̂_E (Theorem M).
Q×Q r>R → inside d (the Lemma-1 tail coercivity is on the whole of D). E-E corner (Q<-P_E<-Q): ĉ_E-type factor 2A_u^E acting on
u^f, i.e. <= 2A_u^E C_ψ (A_u^E+A_ω^E) per unit ‖q‖_W. It is already contained in θ = g_B b̂ d ĉ when b̂ = b̂_int + b̂_E and ĉ = ĉ_int + ĉ_E.
Each r>R entry is counted exactly once. Cut′ is not needed.

## 5. Numbers (floating evaluation of the proved formulas; ν = 0.04, Ω = 0.38249, k0 = 36, K = 7; NOT interval)
| R | |k| | τ | s | 1/ν | C_ψ | K_ω⁰ (L*) | K_ω¹ | K_ψ⁰ (L*) | K_ψ¹ |
|---|---|---|---|---|---|---|---|---|---|
| 25 | 29 | 11.09 | 3.096 | 25 | 0.460 | 100.7 (0.26) | 0.297 | 9.08 (0.26) | 0.027 |
| 25 | 35 | 13.39 | 2.687 | 25 | 0.350 | 98.8 (0.22) | 0.256 | 7.38 (0.22) | 0.019 |
| 100 | 29 | 11.09 | 3.096 | 25 | 0.460 | 201.2 (0.26) | 0.149 | 18.13 (0.26) | 0.013 |
| 100 | 35 | 13.39 | 2.687 | 25 | 0.350 | 197.4 (0.23) | 0.129 | 14.75 (0.23) | 0.010 |
(All |k| = 29..35: mid_bmir_consts.py.) The sup over the band is at |k| = 29 for every entry.
K⁰ ~ √R: that is the physical length 2πR of the trace circle measured in dθ. C_ψ ~ 0.46 is R-free and M-free.
Comparison: the interior Thm B S_∇ = 3840 (R=100), versus b̂_E per unit (A_u^E+A_ω^E) <= 14·max(201, 18) ≈ 2.8e3 in row-ℓ¹ per
trace mode, or 14·0.46 = 6.4 in the V-energy column. The exterior mirror does not change the mixed-norm verdict of MID_NORMTRANSFER.

## 6. Status
| item | status |
|---|---|
| Lemma E_f, Lemma D_f, Theorem M (formulas) | PROVED |
| Keep block count (each r>R entry once) | PROVED (logic) |
| Numbers | floating closed-form eval, NOT interval |
| A_u^E, A_ω^E | inputs; unmeasured (needs x̄). A_ω^E = 0 and A_u^E <= A_u under harmonic continuation of x̄ |
| Weak-conormal transmission rows = the implemented DtN rows | ASSUMED; must be checked against ff_/ccert_ DtN row definition |
| Exterior model: constant-coefficient Oseen + x̄_j forcing only | ansatz (same as vtrace caveat 3); x̄_j-dependent P×P part stays in Δ_R |
| m = ±1 entries in η_coup (P×P) | still OPEN (vtrace flag), not affected by this item |
