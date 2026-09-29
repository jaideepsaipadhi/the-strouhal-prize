# MID_ETS_EST: the norm transfers E_ts, E_st, and N5.5 restated in V/V' (middle item mid-coern-EtsEst, prefix mid_ets_)
This is pure mathematics. The only computation was one quadrature of a closed-form 1-D integral, which took a few seconds; it is recorded inline and there is no script.
I added no MORNING_RUNS entry. User directive to all 15, followed: hand over computation only when absolutely sure, with referee agreement, that the small run closes a gap. None does here.
This work reuses, without redoing: MID_NORMTRANSFER (ℓ¹_ρ ↔ L² transfers, Thm B/C), MID_NOB (the g_B^(1) redesign), the (N1) Jacobian of MIDDLE_LOG, and ASM_THEOREM §2.2 and §8.
It does NOT duplicate MID_NORMTRANSFER. That file transfers **coefficient ℓ¹_ρ** norms. This file transfers the **ASM sup-weighted X** norm and gives the Hilbert restatement.

## 0. Objects
- D = {|x| > 1}, with ξ = ln r and θ the physical angle, so dx = e^{2ξ}dξdθ.
- Computational angle: dθ = Θ_φ dφ, with δ(ξ) ≤ Θ_φ ≤ Θ_max.
- V is the closure of the solenoidal C_c^∞(D) in ‖∇·‖. Tail norm: ‖v‖_T = ‖∇v‖_{L²(D×S¹)}, with the ℓ² sum over time harmonics. The tail data norm is V'.
- For v ∈ V, ‖∇v‖ = ‖ζ‖_{L²}, where ζ = curl v. This follows from ∫|∇v|² = ∫|curl v|² + |div v|² on C_c^∞, together with density.
- ASM X, from §2.2: for k ≥ 1, n_k ∋ sup W²|ω_k|; for k = 0, sup W|ω₀|. Here W² = (1+r)(1+r(1−cos θ)). The time weight is ρ^{|k|}(1+|k|) in ℓ¹ (§8.3).

## 1. Conformal invariance: the Θ_φ Jacobian does not enter the tail norm [PROVED]
|∇v|² dx = (|∂_ξv|² + |∂_θv|²) dξ dθ. The factor e^{2ξ} cancels because the 2-D Dirichlet integral is conformally invariant. In computational variables:
  ‖∇v‖² = ∫ [ (v_ξ + c v_φ)² + Θ_φ⁻² v_φ² ] Θ_φ dξ dφ,  c = a′ sin φ/Θ_φ.
- No factor R² appears here.
- The ~8e5 factor (MID_NORMS; mid-norms caveat 4) appears only for L²(u) or L²(ζ) written in computational measure, where dx = e^{2ξ}Θ_φ dξ dφ.
- Caveat 4 is therefore settled as follows. Measure the tail in ‖∇v‖, never in ‖u‖_{L²}. When a computational-variable norm ‖g‖²_comp = ∫|g|²dξdφ of g = e^{ξ}ζ is used, the only conversion is δ_min‖g‖²_comp ≤ ‖∇v‖² ≤ Θ_max‖g‖²_comp.

## 2. E_st (sup-X → tail) is finite for k ≠ 0 [PROVED]
**Lemma 2.1.** Let ω_k be given with sup_D W²|ω_k| < ∞, and let v_k ∈ V be its velocity. Then ‖∇v_k‖ = ‖ω_k‖_{L²(D)} ≤ E₂·sup W²|ω_k|, where
  E₂² = ∫_D W⁻⁴ dx = ∫_1^∞ 2π r (1+r)⁻¹(1+2r)^{−3/2} dr ≤ ∫_1^∞ 2π(1+2r)^{−3/2} dr = 2π/√3.
- The θ-integral uses ∫_0^{2π}(a − b cos θ)⁻² dθ = 2πa/(a²−b²)^{3/2}, with a = 1+r and b = r.
- Hence **E₂ ≤ (2π/√3)^{1/2} = 1.905** (proved). The quadrature value is 1.718; on D_R it is 1.443 at R = 25 and 1.584 at R = 100.
- This value is R-free. The Θ_φ Jacobian is already inside dx, because the sup is pointwise.

**Corollary 2.2 (E_st for the Schur map).** 𝒞 only sees p-harmonics with |k| ≥ k₀−K ≥ 1, since only the j ≠ 0 harmonics of x̄ cross the cut (MID_NORMTRANSFER §0). Also ℓ² ≤ ℓ¹ in time. Together these give
  ‖∇v_p‖_{ℓ²_k, |k|≥k₀−K} ≤ E₂ · ρ^{−(k₀−K)}(1+k₀−K)⁻¹ · ‖p‖_X.
- **k = 0 is excluded.** Under the weight W, E₁² = ∫_{D_R}W⁻² dx = 29.2 at R = 25 and 72.5 at R = 100, and it grows like R^{1/2}, so E₁ = ∞ on D. The k = 0 row never enters 𝒞, so this does no harm.

## 3. E_ts (tail → sup-X) is infinite [PROVED, negative]
Fix φ ∈ C_c^∞(D) and ψ_ε(x) = ε φ(x₀ + (x−x₀)/ε) e^{ik₀s}. Set v = ∇^⊥ψ_ε ∈ V, so ζ = −Δψ_ε.
- ‖∇v‖ = ‖Δφ‖ is independent of ε.
- sup W²|ζ| ≥ c ε⁻¹ → ∞. Likewise sup W²|∇ζ| ~ ε⁻².
- So no constant E_ts exists from V into the X-norm, nor from V into the sup-W⁴ data norm Y. The latter needs pointwise ∇ω_q for J(ψ̄_j, ω_q).
- This is sharper than FFT_TAIL §2.4 and holds even in the vorticity form.
- **Consequence:** N5.5 written as ‖𝒜⁻¹‖_{Y→X}‖ℬ‖_{T→Y}‖𝒟⁻¹‖‖𝒞‖ is ill-posed, because ‖ℬ‖_{T→Y} = ∞. It must be restated. §4 does this.

## 4. N5.5 restated entirely in V / V' [PROVED given the named inputs]
Work in velocity form on the whole exterior D. The DtN reformulation is equivalent, and exterior coupling is part of the operator. Split in time only: P = {|k| < k₀} and Q = {|k| ≥ k₀}. Write L = DF(x̄) = [[𝒜, ℬ], [𝒞, 𝒟]] : (V_P ⊕ ℝ²) ⊕ V_Q → (V'_P ⊕ ℝ²) ⊕ V'_Q. The Ω and D borders lie only on P, since deg x̄ = K < k₀.
- ℬ and 𝒞 contain only b_j(u, w) = ⟨(ū_j·∇)u + (u·∇)ū_j, w⟩ with 1 ≤ |j| ≤ K.

**Lemma 4.1 (log-Hardy).** For u ∈ V, ‖u/h‖_{L²(D)} ≤ 2‖∇u‖, where h(x) = |x| ln|x|.
- Proof. In (ξ, θ), ‖u/h‖² = ∫|u|²ξ⁻² dξdθ and ‖∇u‖² ≥ ∫|∂_ξu|² dξdθ. Apply the 1-D Hardy inequality ∫_0^∞ g²/ξ² ≤ 4∫g′², with g(0) = 0 (no-slip), on each ray. ∎

**Lemma 4.2.** |b_j(u, w)| ≤ 4 H_j ‖∇u‖‖∇w‖, where H_j := sup_D |x| ln|x| · |ū_j|.
- Proof. div ū_j = div u = 0 and w|_{r=1} = 0, with decay at infinity. So ⟨(ū_j·∇)u, w⟩ = −⟨u, (ū_j·∇)w⟩ and ⟨(u·∇)ū_j, w⟩ = −⟨ū_j, (u·∇)w⟩.
- Each term is ≤ ‖u/h‖·‖hū_j‖_∞·‖∇w‖ ≤ 2H_j‖∇u‖‖∇w‖. ∎
- The alternative is ≤ 4 sup h²|∇ū_j| ‖∇u‖‖∇w‖, by Hardy on both factors. Take the min of the two per j.

**Theorem 4.3 (N5.5-H).** Let A_h := Σ_{1≤|j|≤K} min(H_j, sup h²|∇ū_j|). Then:
- By Young's inequality in time, ‖ℬ‖_{V_Q→V'_P} ≤ 4A_h and ‖𝒞‖_{V_P→V'_Q} ≤ 4A_h.
- Assume 𝒜 is invertible with a_H := ‖𝒜⁻¹‖_{V'_P⊕ℝ² → V_P⊕ℝ²}, and assume d_H := ‖𝒟⁻¹‖_{V'_Q→V_Q}. The latter is exactly the mid-lemma1-hilbert / tail norm (MIDDLE_LOG, line 94).
- If θ_H := ‖𝒜⁻¹ℬ‖‖𝒟⁻¹𝒞‖ ≤ 16 a_H d_H A_h² < 1, then L is invertible V'→V with the usual Schur bound
  ‖L⁻¹‖ ≤ max( (a_H + a_H·4A_h·d_H)/(1−θ_H), d_H(1 + 4A_h(a_H + 4a_H A_h d_H)/(1−θ_H)) ).
- No E_ts or E_st appears, and no Jacobian factor appears (§1).
- MID_NOB's g_B^(1) can replace a_H·4A_h wherever it is sharper.

## 5. What this does NOT settle (honest)
1. **NK compatibility.** Theorem 4.3 bounds DF(x̄)⁻¹ as a map V'→V. The NK Z₂ in pure V on the 2-D exterior fails: ⟨(u·∇)v, w⟩ needs ‖u‖_{L⁴}, which ‖∇u‖ does not control on D (Stokes paradox). A usable NK needs one of two things:
   - (a) The data are sup-X/Y, and Y ↪ V' is finite (the analogue of §2, via the weight of Y). The solution is then upgraded V → X on P by the finite certificate, and on Q by tail regularity. This upgrade is MISSING.
   - (b) NK is run on the mixed space X_P ⊕ V_Q, with ℬ tested only on P-rows (the MID_NOB route) and 𝒞 transferred with E₂ (Cor. 2.2, proved). The remaining one-directional need is covered by MID_NOB. I believe (b) is the viable route.
2. **Inputs.** H_j and A_h are unmeasured. That A_h is finite on the exterior rests on ū_j decaying faster than 1/(r ln r) for j ≠ 0. This is plausible (the oscillatory Oseen part decays faster than the steady part) but NOT proved here; it is a GALDI_B-type input. On D_R alone, H_j ≤ R ln R · ‖ū_j‖_∞ = 460‖ū_j‖_∞ at R = 100.
3. a_H (the P-block in V'→V) is a new certificate quantity. It is a forward-team item, not computed.

## Status
| piece | status |
|---|---|
| §1 conformal invariance; Jacobian only via δ_min, Θ_max for computational norms | PROVED |
| E_st = E₂ ≤ 1.905 (k ≠ 0, R-free), quadrature 1.718 | PROVED (bound); numerical value INDICATIVE |
| E_st at k = 0 under weight W: infinite on D | PROVED (not needed) |
| E_ts = ∞ (V → sup-X, V → Y) | PROVED |
| Log-Hardy, b_j bound 4H_j, Thm 4.3 (N5.5-H) | PROVED given a_H, d_H, A_h |
| A_h finite on D; numbers for a_H, A_h | MISSING / INDICATIVE |
| V ↔ X upgrade for NK | MISSING (route (b) via MID_NOB suggested) |
