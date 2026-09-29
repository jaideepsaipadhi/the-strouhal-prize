# mid_coern_N54 — ASM N5.4 restated in the velocity-H¹ tail norm (item mid-coer-asm-norm)

Pure mathematics. No computation was run. There is no MORNING_RUNS entry.
Sources: MID_COERCIVE (Lemmas C, C′, identities 1.1, 2.1–2.4), mid_coerx_EXTERIOR (X1, X2) and MID_L1H §0.
This file is the replacement text for the ASM_THEOREM tree line "N5.4 spatial tail". The ASSEMBLY team owns ASM_THEOREM.md, so I did not edit it.

## 1. Withdrawn (do not cite)
- "coercivity ν|k|³ > |∇Ω_U|" in vorticity-L² is NOT PROVABLE at the wall. Testing with ζ leaves ν∮ζ∂_nζ, and ζ has no wall condition (MID_COERCIVE §1).
- "M* ≈ 20–30" is NOT SUPPORTED. It counted φ-modes in the thin wake, but the tail must be coercive globally in angle (MID_COERCIVE §4).
- The "L²/H¹ ↔ sup Bernstein factor √N_fin" and the "sup |∇ω̄|" requirement are dropped. The new lemma needs only β, which is a sup of the strain.

## 2. Norms, with the physical-measure Jacobian
Coordinates: ξ = ln r and θ = φ − a(ξ) sin φ, with Θ_φ = 1 − a cos φ ∈ [δ, Θ_max], where δ = 1 − a_max and Θ_max = 1 + a_max. Then
  dx = r dr dθ = e^{2ξ} dξ dθ = e^{2ξ} Θ_φ dξ dφ.
Tail unknown: ψ clamped (ψ = ∂_rψ = 0 at r = 1, and at r = R on the annulus), with v = ∇^⊥ψ and ζ = −Δψ.

(N1) Tail solution norm: ‖v‖_T := ‖∇v‖_{L²(dx)} = ‖ζ‖_{L²(dx)}. The null Lagrangian vanishes for clamped ψ (MID_COERCIVE 2.2).
  In computational variables, with Δ_{ξθ} := ∂_ξ|_θ² + ∂_θ² and g := e^{−ξ} Δ_{ξθ} ψ:
    ‖v‖_T² = ∫ e^{−2ξ}|Δ_{ξθ}ψ|² dξ dθ = ∫ |g|² Θ_φ dξ dφ,
  so  δ ‖g‖²_{L²(dξdφ)} ≤ ‖v‖_T² ≤ Θ_max ‖g‖²_{L²(dξdφ)}.            [PROVED]
  The factor e^{2ξ} in dx cancels against e^{−4ξ} from Δ = e^{−2ξ}Δ_{ξθ}, leaving the e^{−ξ} inside g. Only Θ_φ remains, and it is a bounded, explicit Jacobian.
  Time: the L² norm over one period (Parseval over harmonics k), the same as MID_L1H.
(N2) Tail data norm: ‖f‖_{T′} := sup_{v∈W} Re⟨f, v⟩/‖∇v‖ (the dual of (N1) on the tail subspace W). In the ψ–ω rows the data h (curl of velocity data F) pairs as ⟨h, ψ⟩_{dx} = ⟨F, v⟩_{dx}.

## 3. N5.4 (restated)                                                   [PROVED as math; β MISSING]
Let β := sup_{t, r≥1, θ} r² s/ν. Here s is the positive strain eigenvalue of Ū (closed form r²s = 2|(∂²_{ζc} − ∂_{ζc})Ψ̄|, MID_COERCIVE 1.4). Fix n₀ ≥ 3 with n₀² > 4 + β, and fix Λ > 1. Let W = Ran Q_{n₀} ⊕ span{e_{n,j} : λ_{n,j} > Λ}, where Q_{n₀} is the PHYSICAL-angle projector. Then for every time harmonic (and over a period):
  (a) Re⟨−𝓛v, v⟩ ≥ μ ‖v‖_T²,  with μ = ν(1 − max(β/(n₀² − 4), 1/Λ)).
  (b) ‖𝒟_W⁻¹‖_{T′→T} ≤ 1/μ.
  (c) Computational form: ‖g‖_{L²(dξdφ)} ≤ δ^{−1/2} μ^{−1} ‖f‖_{T′}.
  Existence: on the annulus, Lax–Milgram. On the exterior, for k ≠ 0, rotated Lax–Milgram (mid_coerx X1). For k = 0 it is OPEN: this is the steady exterior Oseen gap, and it is not claimed.

## 4. Data bounds in the physical measure (what N5.5 must feed in)        [PROVED]
Let f ∈ Ran Q_{n₀}, with v in the same range.
(D1) Divergence/velocity form: f = F (velocity data), tested against v. Then
     ‖f‖_{T′} ≤ ‖r F‖_{L²(dx)} / √(n₀² − 4),
  where ‖rF‖²_{L²(dx)} = ∫ e^{4ξ}|F|² Θ_φ dξ dφ.
  Proof: |⟨F, v⟩| ≤ ‖rF‖ ‖v/r‖. The Jacobian gives r^{−2}|v|² dx = e^{−2ξ}(|ψ_ξ|² + |ψ_θ|²) dξ dθ. By (2.1)–(2.4) of MID_COERCIVE, ‖v/r‖² ≤ ‖∇v‖²/(n₀² − 4). This holds on the exterior too, and it does not depend on R.
(D2) Vorticity-row form: h, tested against ψ. Then
     ‖h‖_{T′} ≤ ‖r³ h‖_{L²(dξdθ)} / (n₀ √(n₀² − 4)) ≤ Θ_max^{1/2} ‖e^{3ξ} h‖_{L²(dξdφ)} / (n₀ √(n₀² − 4)).
  Proof: ⟨h, ψ⟩_{dx} = ∫ (e^{3ξ}h)(e^{−ξ}ψ) dξ dθ, and 2πΣ∫ e^{−2ξ} n²|f_n|² ≤ ‖∇v‖²/(n₀² − 4).
  Warning: the weight e^{3ξ} = r³ reaches R³ at the ring. D1 is preferred, consistent with MID_DIVCERT and MID_L1H (div-form data).
(D3) Low-mode part λ > Λ of W: the D1/D2 route fails there because it needs n ≥ n₀. Use the pencil weight instead:
     |⟨F, v⟩| ≤ ‖(ν/σ̃)^{1/2} F‖ · (Λ^{−1/2}) ‖∇v‖.
  This is PROVED, but its constant carries 1/ε_floor wherever σ̃ = ε_floor. Choose ε_floor with this in mind.

## 5. Consistency with MID_L1H (time tail)
Both lemmas use the same pair (V = homogeneous Ḣ¹ velocity, homogeneous H⁻¹ data). The unified tail norm is therefore ‖∇v‖ (+‖v‖ for the time tail), and the Schur blocks ‖ℬ‖ and ‖𝒞‖ must be computed between the finite-block norm and (T, T′).
Scale warning (MID_L1H §3): any H⁻¹→H¹ tail inverse is ≥ 1/ν = 25. Here 1/μ ≤ 2/ν = 50 at μ = ν/2. This is not a defect of the lemma; it is dimensional.

## 6. Remains
- β from the certified orbit (a finite evaluation of 1.4). INDICATIVE: β ≈ 53·R (Oseen wake), so n₀ ≈ 37/52/73 strictly at R = 25/50/100.
- The norm transfers between the ASM X (sup-weighted) norm and T. Pointwise sup does not follow from ‖∇v‖ without extra regularity, so E_ts/E_st stay MISSING (the mid-trunc referee item 6). This matters for N5.5.
- The k = 0 exterior existence (Oseen).
- The pencil ε's for the Chebyshev transfer (MID_COERCIVE §3).
- The φ-basis cost of a θ-projector: ≈ 2n₀ φ-modes, above Nφ ≈ 96 at R = 100.
