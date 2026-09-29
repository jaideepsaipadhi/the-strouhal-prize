# MID_NTH_HILBERTP — Hilbert (Gram-dual) P-norm: b̂, ĉ without the N·M factor (item mid-nt-hilbertP, prefix mid_nth_)
Pure mathematics. Nothing was run. No MORNING_RUNS entry: every remaining number needs x̄ (spectral orbit) or the finite LU,
so no small computation closes a gap here. Standing direction (user, to all 15) followed: hand over computation only when
absolutely sure, with referee agreement, that the small run closes out the gap.
Reuses, does not redo: MID_NORMTRANSFER (row functionals Φ_nm, Lemma 1, §5 failure of ℓ¹), MID_ETS_EST Lemma 4.1 (log-Hardy,
‖u/h‖ ≤ 2‖∇u‖, h = r ln r, 1-D Hardy on rays) and Thm 4.3 (V/V' Schur, 4A_h), MID_L1H (tail V'→V, d_H), MID_NOB §2 (g_B^(1)).
Relation to MID_NOB: MID_NOB bounds G = ‖𝒜⁻¹ℬ‖ into the SUP-type X'_P. This file is the HILBERT alternative (remedy (i));
it bounds the same G into a V-type X_P. Neither replaces the other; the assembler chooses the smaller θ. No overlap in proofs:
here the new content is (a) the finite-coefficient realisation of V'_P with Bessel constant exactly 1, (b) the vorticity-row flux
bound on D_R only (no exterior decay assumption), (c) how ℓ¹ enters only inside the finite matrix, (d) the resulting θ.

## 0. Setting
P rows (time-only split, MID_NORMS N5): harmonics |k| < k₀, Galerkin rows ℓ_{k,i}(F) = ⟨F_k, φ_i⟩_{L²(D_R)}, i = (n,m),
φ_i ∈ H¹₀(D_R) (Φ_nm of MID_NORMTRANSFER §1, or ψ_{n,m} of MID_NOB §2; any finite family works). Non-Galerkin rows
(wall, DtN, phase, D) are few and keep their own weighted norm; they are not hit by ℬ (MID_NORMTRANSFER §0) and are omitted below.
Γ^{(k)}_{ij} := ⟨∇φ_i, ∇φ_j⟩_{L²(D_R)} (Hermitian positive definite, finite; k-independent, write Γ). Γ = L Lᴴ (Cholesky).
Unknowns on P: stream coefficients s_k with u_p = ∇^⊥ψ_p; K_ij := ⟨∇∇^⊥T_i, ∇∇^⊥T_j⟩ on D_R, i.e. ‖∇u_{p,k}‖²_{D_R} = s_kᴴ K s_k, K = R_Kᴴ R_K.
Norms (all ℓ² in time, ρ_t = 1):
  Y_P (data):  ‖c‖²_{Y_P} := Σ_k c_kᴴ Γ⁻¹ c_k = Σ_k ‖L⁻¹c_k‖²₂.
  X_P (unknown): ‖s‖²_{X_P} := Σ_k s_kᴴ K s_k   (= ‖∇u_p‖²_{L²(D_R×T)}).
  Tail: V_Q with ‖q‖ = ‖∇u_q‖_{L²(D×T)} (MID_L1H), data V'_Q.

## 1. Lemma 1 (Gram-dual realisation; Bessel constant 1) [PROVED]
For c_i = ⟨F, φ_i⟩ with F = ∇·G + g, G ∈ L²(D_R)², the vector c satisfies
  cᴴΓ⁻¹c = sup_{φ ∈ span φ_i, φ≠0} |⟨F,φ⟩|²/‖∇φ‖² ≤ ‖F‖²_{H⁻¹(D_R)};  in particular ‖c‖_{Γ-dual} ≤ ‖G‖_{L²} if g = 0.
Proof. For φ = Σ y_i φ_i: ⟨F,φ⟩ = yᵀc (conjugations aside), ‖∇φ‖² = yᴴΓy; sup_y |yᵀc|²/yᴴΓy = cᴴΓ⁻¹c (Cauchy–Schwarz in the Γ inner
product). Then |⟨∇·G, φ⟩| = |⟨G,∇φ⟩| ≤ ‖G‖‖∇φ‖ (φ = 0 on ∂D_R). ∎
Consequence: no row count appears. The ℓ¹ sum in MID_NORMTRANSFER Thm B (S_∇ ~ (2M+1)(N+1)·O(L^{-3/2})) is replaced by the constant 1.
Remark (diagonal weighted ℓ², the literal "weighted-ℓ²" option). With w_i = ‖∇φ_i‖⁻¹: Σ w_i²|c_i|² ≤ λ_max(Γ̂)‖G‖², Γ̂ = D^{-1/2}ΓD^{-1/2}
the normalised Gram. λ_max(Γ̂) ≤ max row sum of |Γ̂| (Gershgorin); Γ̂ is banded in m (|m−m'| ≤ 4, from Th⁴) but NOT in n for Φ_nm,
so this constant is not known to be O(1). The Gram-dual norm is exact and costs one Cholesky; it is the recommended choice.

## 2. Theorem B_H (tail → P rows) [PROVED given the orbit numbers below]
Vorticity form (the velocity form would need ∇∇φ_i ∉ L² at x = ±1; MID_NOB §4 note). Band harmonic k, 1 ≤ |j| ≤ K, l = k−j ∈ Q:
(ℬq)_k = ∇·G_k, G_k = −Σ_j (ω_{q,l} ū_j + ω̄_j u_{q,l}) on D_R (both terms divergence form since ∇·ū_j = ∇·u_q = 0).
‖ω_{q,l}ū_j‖_{L²(D_R)} ≤ ‖ū_j‖_{∞,D_R}‖ω_{q,l}‖ = ‖ū_j‖_{∞,D_R}‖∇u_{q,l}‖   (‖ω‖ = ‖∇u‖ for div-free u ∈ H¹₀(D)).
‖ω̄_j u_{q,l}‖_{L²(D_R)} ≤ sup_{D_R} h|ω̄_j| · ‖u_{q,l}/h‖ ≤ 2 H^ω_j ‖∇u_{q,l}‖   (MID_ETS_EST Lemma 4.1).
Lemma 1 per k, then Young's inequality in time (ℓ¹ in j ∗ ℓ² in l):
  **b̂_H := ‖ℬ‖_{V_Q → Y_P} ≤ Σ_{1≤|j|≤K} ( ‖ū_j‖_{∞,D_R} + 2 H^ω_j ),  H^ω_j := sup_{D_R} r ln r |ω̄_j|.**
Only D_R enters (test functions vanish at r = R), so, unlike MID_ETS_EST caveat 2, NO decay of x̄ for r > R is needed here;
trivially H^ω_j ≤ R ln R ‖ω̄_j‖_{∞} (= 460‖ω̄_j‖_∞ at R = 100) — this crude bound is the one soft spot; the true sup of r ln r|ω̄_j|
is a quadrature of x̄ (the shedding harmonics are concentrated in the near wake, so it is expected to be much smaller; ESTIMATE only).
Alternative for the second term (min per j): ‖ω̄_j u_q‖ ≤ ‖ω̄_j‖_∞ ‖u_q‖_{L²}, usable if the tail lemma also delivers
‖u_q‖_{L²} ≤ (k₀Ω)^{-1/2}·(…) (time-Hilbert pairing of MID_L1H gives ‖|∂_t|^{1/2}u‖ control); CONDITIONAL, not proved here.
No N, M, R-power or extension constant appears.

## 3. Theorem C_H (P → tail data) [PROVED on D_R; exterior continuation still MISSING]
Velocity form on the tail side (tail test w ∈ V, generic, so it is legal): ⟨(𝒞p)_{l}, w⟩ = −Σ_j⟨u_{p,l−j}⊗ū_j + ū_j⊗u_{p,l−j}, ∇w⟩.
On D_R: ‖u_p⊗ū_j‖ ≤ ‖u_p/h‖_{D_R}·sup_{D_R} h|ū_j| ≤ 2H^u_j‖∇u_p‖_{D_R}, using the 1-D Hardy inequality on [0, ln R] with g(0) = 0
(no-slip at r = 1; Hardy holds on a finite interval with the same constant 4). Young in time:
  **ĉ_H := ‖𝒞‖_{X_P → V'_Q} ≤ 4 Σ_{1≤|j|≤K} H^u_j,  H^u_j := sup_{D_R} r ln r |ū_j|**   (+ exterior term, see below).
This is MID_ETS_EST Lemma 4.2 restricted to D_R; the new point is that it is now bounded by the X_P norm ‖∇u_p‖_{D_R}, which is
exactly s_kᴴKs_k — so no ℓ¹ → L² embedding (E1–E4 with N², M) is used. The factor 2A_u(3.30N² + 11.6M) of MID_NORMTRANSFER Thm C is gone.
Exterior: the r > R continuation of p contributes Σ_j ‖u_p^{ext}⊗ū_j‖_{L²(r>R)}; this is η_coup of the exterior block (ASM_SCHUR §4)
and needs (i) a P-norm term ‖∇u_p^{ext}‖ for the chosen continuation, (ii) decay of ū_j (MID_ETS_EST caveat 2). NOT closed here.

## 4. ℓ¹ only inside the finite matrix [PROVED]
With 𝒜 the finite P block (per k, block-coupled in k), set M := R_K 𝒜⁻¹ L (Γ = LLᴴ, K = R_KᴴR_K). Then
  a_H := ‖𝒜⁻¹‖_{Y_P→X_P} = ‖M‖₂ ≤ √(‖M‖₁‖M‖_∞)   (Riesz–Thorin / Hölder).
Band version (time-only split: ℬ hits all (n,m) of band harmonics k₀−K ≤ |k| < k₀; Γ is block-diagonal in k, so Lemma 1 applies to the
band blocks exactly, no Schur-complement loss): M_b := R_K 𝒜⁻¹ L P_b,
  **g_B^H := ‖M_b‖₂ ≤ √(‖M_b‖₁‖M_b‖_∞)**, and G_H := ‖𝒜⁻¹ℬ‖_{V_Q→X_P} ≤ g_B^H · b̂_H.
The ℓ¹/ℓ∞ matrix norms are computed from the same interval LU as a (|P_b| extra solves), i.e. ℓ¹ lives only inside the finite
certificate, as requested. If a spatial cut Q_sp is also used, the band vector is (c_b, 0) and costs the extra factor
κ_b = λ_max(Γ_bb^{1/2}(Γ/Γ_oo)^{-1}Γ_bb^{1/2})^{1/2} ≥ 1 (Schur complement of Γ); with the time-only split κ_b = 1.

## 5. Resulting θ for ASM_SCHUR [PROVED as a formula; all inputs MISSING/unmeasured]
  **θ_H = G_H · d_H · ĉ_H ≤ g_B^H · d_H · [Σ_j(‖ū_j‖_{∞,D_R} + 2H^ω_j)] · [4Σ_j H^u_j + η_coup-term]**,  d_H = ‖𝒟⁻¹‖_{V'_Q→V_Q} (MID_L1H).
  B_P = (a_H + G_H d_H)/(1−θ_H),  B_Q = d_H(1 + ĉ_H B_P)   (ASM_SCHUR §1 verbatim, Hilbert inputs).
Comparison with MID_NORMTRANSFER §5 (ℓ¹): the ℓ¹ product carried 2K·S_∇·(3.30N² + 11.6M) ≈ 6e8 (R=100,N=40,M=30) per unit of orbit
amplitudes; here the corresponding mode-count factor is 1. What remains in θ_H is only orbit sizes (Σ‖ū_j‖, H^ω, H^u), d_H and
g_B^H. Whether θ_H < 1 is UNDECIDED: it needs x̄ and the finite LU. The Hardy weight r ln r (≤ 460 on D_R at R=100) is the
honest risk: if x̄'s shedding harmonics are not small beyond r ~ 10, H^u, H^ω may be O(10–100) and θ_H fails; then use the
MID_NOB g_B^(1) route (which weighs |∇ψ_i| against ū_l directly, without the Hardy weight) or the L²-conditional alternative of §2.
Consistency required by the assembler: the whole NK space must then be V-type on P (not the sup-type X' of ASM §8–9); the
quadratic term in V is bounded by Ladyzhenskaya (MID_NOB §4 (Q,Q) line), so Z2 exists, but the X'→Y' Lip of MID_NOB §1 does
not transfer verbatim — a V-norm Lip constant must be written (not done here). This is a genuine fork (Hilbert vs sup), not a merge.

## Status
| piece | status |
|---|---|
| Lemma 1: Gram-dual Y_P realises V'_P on the span, Bessel constant exactly 1 | PROVED |
| Diagonal weighted-ℓ² variant, constant λ_max(Γ̂) | PROVED as bound; size not known (Γ̂ not banded in n) |
| Thm B_H: b̂_H ≤ Σ_j(‖ū_j‖_∞ + 2H^ω_j), D_R only, no N·M, no extension, no exterior decay | PROVED given x̄ numbers |
| Thm C_H: ĉ_H ≤ 4Σ_j H^u_j on D_R (finite-interval Hardy) | PROVED; exterior continuation MISSING (η_coup) |
| a_H, g_B^H via √(‖M‖₁‖M‖_∞), ℓ¹ only inside LU; κ_b = 1 for time-only split | PROVED |
| θ_H formula for ASM_SCHUR | PROVED formula; value UNDECIDED (x̄, LU, d_H missing) |
| V-type Lip/Z2 for the Hilbert fork | NOT DONE (needed if this fork is chosen) |
Files: MID_NTH_HILBERTP.md (this). No scripts, no runs, no MORNING_RUNS entry.
