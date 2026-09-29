# MID_PHASE_VV — the Floquet phase condition inside the finite block M_VV (item mid-phase-VV, prefix mid_phasevv_)

This is pure mathematics. The only code is mid_phasevv_check.py, a Euclidean toy sanity check that runs in under 1 s and is not a certificate. There is no MORNING_RUNS entry.
Setting and notation are from MID_COER_SCHUR §0 and §4: H = V ⊕_a T, T = W ⊕ Q, 𝒟 = ∂_t + νA + B, τ_T from Theorem J, and ε_W = max(β/(n₀²−4), 1/Λ) (Lemma C′). The phase and frequency algebra is from PHASE_BORDER2 and ASM Prop 3/4. This item closes risk 4 of mid-coer-schur ("the Floquet phase-mode risk for δ_V is real").

## 0. Unknowns and the bordered operator
- The time variable is s = Ωt. The unknown is (v, s_Ω) ∈ Ĥ := H × ℝ, with norm ‖(v,s)‖² = ‖∇v‖² + w_Ω² s².
- The data are (f, g) ∈ Ĥ′ := H′ × ℝ, with norm ‖(f,g)‖² = ‖f‖²_{H′} + g²/w_Ω².
  - The two norms are dual to each other, and w_Ω > 0 is a free scaling.
- 𝒟_B(v, s) := (𝒟v + s·b, ℓ(v)).
  - b := ∂_Ω F(x̄) = ∂_s Ū (as an H′ functional). This is exact: Ω enters only through Ω∂_s.
  - ℓ is the phase row.
- **Phase-row choice (P):** ℓ(x) := a(φ, x) with φ ∈ V. The recommended choice is φ = Π_V ∂_s Ū / ‖Π_V ∂_s Ū‖, where Π_V is the a-projection.
  - FINDING: the spec_orbit point-evaluation row Im Σ conj(φ_j) ω₁(z_j) is NOT bounded on H, because ω = curl v is only L² in the H-norm ‖∇v‖. That row is admissible only in the weighted-sup X of ASM, not in the H-framework of the tail and Schur lemmas. Inside this framework, (P) is required.

## 1. The unbordered block cannot work [PROVED]
**Prop 1.**
- (a) At an exact orbit x*, 𝒟(x*)∂_s x* = 0, so no choice of V gives q = δ_V η_VT γ_TV < 1. That inequality would prove 𝒟(x*) invertible.
- (b) At any x̄, with v̄ := ∂_s x̄: differentiating F(T_σ x̄) at σ = 0 (the equation is autonomous) gives exactly 𝒟(x̄)v̄ = ∂_s F(x̄). Hence
  δ_V ≥ ‖Π_V v̄‖ / ( ‖∂_s F(x̄)‖_{H′} + ‖D_VT‖_{T→V′} ‖Π_T v̄‖ ).
  - Proof: M_VV Π_V v̄ = Π_V′𝒟 v̄ − D_VT Π_T v̄.
  - So δ_V → ∞ as the residual → 0 and V is refined. The unbordered outer Schur step degrades exactly as the approximation improves.
  - Even when q < 1 does hold, ‖𝒟(x̄)⁻¹‖ ≥ 1/(Lip·‖x̄ − x*‖), so the NK Z₀ ≥ 1. This is the H-norm form of ASM Prop 3.
- The toy check (mid_phasevv_check.py) shows δ_V ≈ 1e2–1e3 against the lower bound, while the bordered δ_B = O(1–50).

## 2. The bordered finite block [PROVED]
- Split Ĥ = V̂ ⊕ T, with V̂ := V × ℝ. The splitting is orthogonal (a ⊕ weighted ℝ), and Ĥ′ = V̂′ ⊕ T′ splits Pythagoreanly (Riesz), as in MID_COER_SCHUR §4.3.
- The blocks are:
  - M_B = [[M_VV, b_V], [ℓ_V, 0]], of size (n+1)×(n+1), where (b_V)_i = ⟨b, e_i⟩ and (ℓ_V)_j = a(φ, e_j).
  - Ĉ_TV(v, s) = D_TV v + s·b_T, where b_T := b|_T ∈ T′.
  - Ĉ_VT t = (D_VT t, ℓ(t)) = (D_VT t, 0). Under (P), ℓ vanishes on T by a-orthogonality.
  - D_TT is unchanged, so Theorem J and τ_T are unchanged.
- **Block bounds:**
  - η̂_VT = η_VT exactly, because the phase row has no T-part.
  - γ̂_TV ≤ ( γ_TV² + β_b²/w_Ω² )^{1/2}.
  - β_b := ‖b_T‖_{T′} ≤ √(νε_W)·Φ_b, where Φ_b := ‖Σ̃^{-1/2} ∂_s Ū‖.
  - The Q-part of b is 0 EXACTLY, because ∂_s Ū has harmonics |k| ≤ K̄ < k₀ (F2).
  - The W-part uses the same weighted Cauchy–Schwarz as (4.1).
- **Theorem B (bordered outer Schur).** Let δ_B := ‖M_B⁻¹‖_{V̂′→V̂}. This is a finite (n+1)-matrix norm in the Gram metric diag(a-Gram, w_Ω²). If
  q_B := δ_B · η_VT · γ̂_TV < 1,
  then 𝒟_B : Ĥ → Ĥ′ is invertible, and ‖𝒟_B⁻¹‖ is given by the MID_COER_SCHUR (4.3) formula with δ_V → δ_B and γ → γ̂.
  - Proof: the proof of (4.3) is unchanged. It uses only the orthogonal splitting and the invertibility of D_TT. ∎
- **Corollary (H1 in the H-framework).** Under (H_W), D_TT is an isomorphism (Theorem J). Ĉ_VT and Ĉ_TV are finite rank. So 𝒟_B is a finite-rank perturbation of diag(M_B, D_TT) and is Fredholm of index 0.
  - By PHASE_BORDER2 Theorem 2, 𝒟_B is then invertible if and only if the multiplier 1 is algebraically simple and ℓ(∂_s x*) ≠ 0.
  - This gives ASM H1 in the H setting, conditional on (H_W) at k = 0, which is OPEN. It does not replace (M1) in the weighted-sup X.

## 3. δ_B stays bounded, uniformly in refinement [PROVED]
**Theorem U.** Let β* := ‖𝒟_B(x̄)⁻¹‖_{Ĥ′→Ĥ} be the continuum bordered inverse bound, and let p := ‖Ĉ_VT D_TT⁻¹ Ĉ_TV‖ ≤ η_VT γ̂_TV.
- (i) S := M_B − Ĉ_VT D_TT⁻¹ Ĉ_TV has ‖S⁻¹‖ ≤ β*, because S⁻¹ is the V̂V̂ block of 𝒟_B⁻¹.
- (ii) If β* p < 1, then δ_B ≤ β*/(1 − β* p). Consequently q_B ≤ β*p/(1 − β*p).
- (iii) q_B < 1 is guaranteed once β* η_VT γ̂_TV < 1/2.
- (iv) Conversely, q_B < 1 gives ‖S⁻¹‖ ≤ δ_B/(1 − q_B). So the finite check is sharp up to a factor of 2.
- Proof: (i) is block inversion. (ii) M_B = S + (M_B − S), followed by a Neumann series. ∎

The threshold depends only on β*, which is residual-independent, and not on ‖F(x̄)‖. This is the opposite of Prop 1(b).

β* is bounded by PHASE_BORDER2 §3 in the Ĥ norms:
β* ≤ (1 + 1/τ_p)(1 + 1/τ_A)‖A_⊥⁻¹‖ + 1/(τ_A‖b‖) + 1/(τ_p‖ℓ‖),
using the near-orbit Neumann version.
- With the choice φ = Π_V ∂_s Ū / ‖·‖, τ_p = ‖Π_V ∂_s Ū‖/‖∂_s Ū‖ ≥ (1 − ‖Π_T ∂_s Ū‖²/‖∂_s Ū‖²)^{1/2}, which is ≈ 1 [PROVED].
- τ_A is the Floquet simplicity angle. It is a property of the orbit and is NOT computed.
- Recommended scaling: w_Ω := ‖b‖_{H′}. This makes the ℝ component O(1) relative to the others. Every quantity above is invariant under a joint rescaling.

## 4. Required size of ε_W (Λ, n₀)
Write τ_T = √(1+λ²)/c_* (≈ 1/μ). Define the band quantities (sups over v ∈ V):
- Φ_V = sup ‖Σ̃^{-1/2}F(v)‖/‖∇v‖;
- Φ*_V is the same with F*;
- A_V = sup ‖Ũv‖/‖∇v‖;
- Ψ_V = sup ‖P_{≥k₀}F*(v)‖/‖∇v‖. This is nonzero only through the v_k with |k| ≥ k₀ − K̄.

Then [PROVED, algebra from (4.1)/(4.2)]:
p ≤ [ √(νε_W) τ_T Φ*_V + τ_Q Ψ_V ] · [ νε_W(Φ_V² + Φ_b²/w_Ω²) + 2A_V² ]^{1/2}.

**Sufficient design rule [PROVED as an implication].** Split the budget 1/(2β*) into halves.
- (R1) Q-cross term (ε_W-independent; controlled by k₀ and the band): τ_Q Ψ_V (√2 A_V + √(νε_W) Φ̂_V) ≤ 1/(4β*), where Φ̂_V² := Φ_V² + Φ_b²/w_Ω².
- (R2) W-term: ε_W ν τ_T Φ*_V Φ̂_V + √(νε_W) τ_T Φ*_V √2 A_V ≤ 1/(4β*).
- If (R1) and (R2) hold, then q_B < 1.
- With τ_T ≈ 2/ν (μ = ν/2) and A_V small, the leading form of (R2) is
  **ε_W ≤ 1 / (8 β* Φ*_V Φ̂_V)**, i.e. **Λ ≥ 8β*Φ*_VΦ̂_V** and **n₀² ≥ 4 + 8 β β* Φ*_V Φ̂_V**.
- Compared with the μ = ν/2 values of MID_COERCIVE §4 (Λ = 4, n₀² − 4 ≥ 4β), both Λ and n₀² − 4 grow by the factor 2β*Φ*_VΦ̂_V.

**Numbers [INDICATIVE only; there are no orbit-based inputs].**
- If β* ~ 10, Φ ~ Φ* ~ 3 (the O(G) sizes), then Λ ≳ 720 and n₀ ≈ 2.5–3× the MID_COERCIVE n₀ (37–73). That is n₀ ~ 100–220.
- Honest risk: the ∂_t part of F(v) (F3) contributes kΩ‖Σ̃^{-1/2}v‖. If Σ̃ decays like the far-wake strain (Σ̃^{-1/2} ~ r), this is up to ~k₀ΩR/√Σ̃_min. Φ_V could then be O(1e2–1e3), not O(3). In that case ε_W ~ 1e-6 and dim V is prohibitive.
  - Mitigation, NOT PROVED: bound the ∂_t coupling separately in the L² pairing, |ikΩ⟨v, w⟩| ≤ k₀Ω‖v‖_{L²}‖w‖_{L²}. Build V from pencil eigenfunctions whose weight includes a constant floor σ₀ on r ≤ R, so that ‖w‖_{L²(r≤R)} ≤ (ε_W ν/σ₀)^{1/2}‖∇w‖.
  - This trades Φ_V for k₀Ω/√σ₀. It is not worked out here.

## 5. Status
- PROVED:
  - Prop 1: the unbordered route fails, with an explicit lower bound on δ_V.
  - The bordered block form and η̂ = η.
  - The γ̂ bound, including b_Q = 0 exactly.
  - Theorem B.
  - The Fredholm index-0 corollary (conditional on (H_W)).
  - Theorem U (δ_B ≤ β*/(1−β*p); q_B < 1 if β*ηγ̂ < 1/2).
  - The design rules (R1)/(R2) as implications.
- REQUIRED CONVENTION: the phase row must be ℓ = a(φ, ·) with φ ∈ V. Point evaluation of ω is not H-bounded.
- CHECKED (toy only, mid_phasevv_check.py, <1 s): the δ_V lower bound and δ_B ≤ β*/(1−β*p) hold in 3 random instances.
- INDICATIVE: Λ ≳ 7e2 and n₀ ~ 1e2–2e2. The inputs β*, τ_A, Φ_V, Φ*_V, Φ_b, A_V and Ψ_V are NOT computed and need x̄, V_Λ and Σ̃.
- OPEN: (H_W) at k = 0 (as before); the size of the ∂_t contribution to Φ_V (§4 risk); τ_A (Floquet simplicity angle).
- No MORNING_RUNS entry. No small run is certain to close a gap: every input needs the spectral orbit, which does not exist yet. Standing direction (all 15): hand over computation only when absolutely sure, with referee agreement, that the small run closes the gap.
