# mid_vtrace_TRACE — trace bound for the vortical exterior continuation; Cut/Keep check (item mid-vort-trace)
Pure mathematics. Only check: <1 s closed-form evaluation (mid_vtrace_consts.py). No MORNING_RUNS entry.
Closes caveat (2) of mid-nt-exterior-c (mid_ntx_EXTERIOR §3). It also settles caveat (1) and finds a new gap.

## 1. Setting
E = {r>R}, k ≠ 0, τ := |k|Ω, ν = 0.04. The vortical continuation ω = ω_{p,k} on E is the H¹(E) solution of
  L ω := ikΩ ω − νΔω + ∂₁ω = 0 in E,  ω = g on r = R   (the Oseen-resolvent / exponential-wake-kernel row).
(H_ω): ω ∈ H¹(E). This holds for the physical continuation, since the kernel K_k decays like e^{−c_k r} with c_k > 0.
By (E) below with g = 0, it is unique in H¹(E).
ψ_p = ψ_h + ψ_ω on E. ψ_h is the harmonic part carrying the ψ trace (Thm X). ψ_ω ∈ D^{1,2}_0(E) is the
Lax–Milgram (Riesz) solution of −Δψ_ω = ω, with zero trace at r = R.

## 2. Lemma D (no weight) [PROVED]
‖∇ψ_ω‖_{L²(E)} ≤ τ⁻¹ (ν‖∇ω‖_{L²(E)} + ‖ω‖_{L²(E)}).
Proof. For φ ∈ C_c^∞(E), the weak form gives ikΩ∫ωφ̄ = −∫(ν∇ω − e₁ω)·∇φ̄, using ∫∂₁ωφ̄ = −∫ω∂₁φ̄. Since ω, ∇ω ∈ L², the
right side is continuous in ‖∇φ‖. By density this holds on D^{1,2}_0(E). Take φ = ψ_ω: ‖∇ψ_ω‖² = ∫ωψ̄_ω ≤ τ⁻¹(ν‖∇ω‖+‖ω‖)‖∇ψ_ω‖. ∎
This REPLACES the log-Hardy weight r ln(r/R) of mid_ntx §3, which was the non-integrable obstruction.

## 3. Lemma E (energy estimate with lifting; no e^{R/2ν}) [PROVED]
Lifting ℓ = χ(r)g(θ), χ = (1−(r−R)/L)_+, L > 0 free. ω₀ := ω − ℓ ∈ H¹₀(E), and L ω₀ = −Lℓ weakly:
  ⟨Lℓ,v⟩ = ikΩ∫ℓv̄ + ν∫∇ℓ·∇v̄ + ∫∂₁ℓ v̄.
Test with v = ω₀, and let a = ‖ω₀‖, b = ‖∇ω₀‖, N := |⟨Lℓ,ω₀⟩| ≤ αa + βb, where α = τ‖ℓ‖ + ‖∇ℓ‖ and β = ν‖∇ℓ‖.
 Re: Re∫∂₁ω₀ω̄₀ = ½∫∂₁|ω₀|² = 0 (H¹₀), so νb² ≤ N.
 Im: τa² ≤ N + |∫∂₁ω₀ω̄₀| ≤ N + ab ≤ N + (τ/2)a² + b²/(2τ), so a² ≤ (2γ/τ)N with γ := 1 + 1/(2ντ).
Then √N ≤ S := α√(2γ/τ) + β/√ν, so
 ‖ω‖ ≤ S√(2γ/τ) + ‖ℓ‖,  ‖∇ω‖ ≤ S/√ν + ‖∇ℓ‖.
Lifting norms (exact integrals; G0 = ‖g‖_{L²(dθ)}, G1 = ‖g_θ‖_{L²(dθ)}):
 ‖ℓ‖² = G0²(RL/3 + L²/12),  ‖∇ℓ‖² ≤ G0²(R/L + 1/2) + G1² L/(3R).
The trace-to-coefficient step is as in mid_ntx §2(c,d): g(φ) = Σ_m(Σ_n ω_{knm})e^{imφ}, so G0 ≤ √(2π)·T0 and
G1 ≤ √(2π)(δ_R(2−δ_R))^{−1/4}·T1, with T0 = Σ|ω_{knm}| and T1 = Σ|m||ω_{knm}| ≤ M_ρ‖ω_k‖_{ℓ¹_ρ}. ∎
Mechanism: the imaginary part (τ = |k|Ω ≠ 0) controls ‖ω₀‖ in unweighted L². The cost 1/(ντ²) is exactly the wake
length 1/c_k. The e^{x₁/2ν} conjugation, and with it the modal factor e^{R/2ν} (flag F1), never appears.

## 4. Theorem V [PROVED]
Under (H_ω), ‖u_{p,k}‖_{L²(E)} = ‖∇ψ_{p,k}‖ ≤ C_E ρ_t^{−|k|}‖ψ_p‖_{ℓ¹_ρ} (Thm X, harmonic part) + C_ω(k,R,M)·‖ω_{p,k}‖_{ℓ¹_ρ},
with C_ω = τ⁻¹(ν‖∇ω‖ + ‖ω‖) per unit trace from §3, minimised over L. Hence
 ĉ_E ≤ 2A_u^E ρ_t^{−(k₀−K)} max(C_E, sup_{k₀−K≤|k|<k₀} C_ω(k)) (P in the SUM norm, MID_NTP; the sharp constant, mid_pnorm §2) [patched by mid-pnorm-fix28; was C_E + C_ω, which is valid but loose]. With k₀−K=28 (mid_kpin): ĉ_E = 2A_u^E ρ_t^{−28} C_E, since C_ω* ≤ 8.39 / 4.23 < C_E.
C_ω is decreasing in |k| (every factor decreases in τ), so the sup is attained at |k| = k₀−K.
The V-norm is ‖∇w‖_{L²(D)}, the same as Thm C/X, so C_E now covers the full exterior field.
Values (floating evaluation of the proved formula, ρ = 1, T1 ≤ M T0, best L):
| R, M | |k|=1 | 5 | 10 | 20 | 30 | 36 |
|---|---|---|---|---|---|---|
| 100, 30 | 1.42e4 | 255 | 56 | 14.4 | 7.05 | 5.22 |
| 25, 24 | 9.7e3 | 140 | 29.1 | 7.29 | 3.55 | 2.63 |
For P harmonics (|k| ≥ k₀−K = 28, Ω ≥ 0.37; mid_kpin, interval), C_ω* ≤ 8.39 (R=100) / 4.23 (R=25) [patched by mid-pnorm-fix28]. This is below C_E = 16–20 and ≪ the interior 3.30N²+11.6M.
Caveat: the bound grows like 1/(ν τ²) as |k| falls. It is useless for |k| = 1 (1.4e4), so it must NOT be reused for
low-k rows (for example asm η terms).

## 5. Caveat (1): Cut vs Keep against ASM_ETACOUP / ASM_SCHUR §4 [CHECKED]
- ASM_SCHUR §4 applies Δ_R ONLY to the P-operator: 𝒜 = 𝒜_R + Δ_R, a ≤ a_R/(1−a_Rη_ext), g_B ≤ g_{B,R}/(1−a_Rη_ext).
  The factor 1/(1−a_Rη_ext) corrects A⁻¹. It does not bound the r>R part of B (P←Q) or of 𝒞 (Q←P).
- ASM_ETACOUP defines η_coup,k = ‖K_k*(1_{r>R}Σ_m T_m ·)‖_{X→X_k} for every row k ≥ 1 over ALL columns h, and
  ASM_ETACOUP_TR Thm A makes it uniform in k. So the NUMBER already dominates the P↔Q r>R entries (rows k₀−1,k₀ with
  columns across the cut). The FORMULA they are fed into (the P-block Neumann) does not use them.
- Verdict: under Cut as currently assembled, the P↔Q r>R entries of Δ_R are counted ZERO times, not twice. That is a
  gap, not a double count. Two consistent fixes, each counting them exactly once:
  (Cut′) Apply the Neumann step to the full DF: B₀ ≤ B₀,R/(1 − B₀,R η_ext), with η_ext = sup_k η_coup,k (all rows,
       Thm A), and set ĉ_E = b̂_E = 0 in §1/§6.
  (Keep) Keep them in 𝒞 (Thm X + Thm V here) and in B (the mirror bound, NOT written). Restrict η_ext to the P×P block.
       Using the full-h η_coup there is a valid over-bound, and there is no double count, because 𝒞/B act on different
       block positions.
  Either is fine. Mixing them (Cut for 𝒞 and P-only Neumann) is the zero-count error.
- NEW FLAG: ASM_ETACOUP T_m takes m ∈ {0, ±2}. The k ← k∓1 entries via v̄_{±1}, ω̄_{±1} (the dominant shedding harmonic)
  are absent from η_coup. Only k=0←±1 (Lemma A) is treated. This must be added or justified. Since η_coup already fails
  (≫1), this does not change that verdict.

## 6. Status
| item | status |
|---|---|
| Lemma D (weight-free H⁻¹ via the equation) | PROVED |
| Lemma E (energy/lifting trace bound, no e^{R/2ν}) | PROVED under (H_ω) |
| Thm V, C_ω table | PROVED formula; values are floating evaluation (not interval) |
| Caveat (1) | CHECKED: zero-count under the current assembly; fix Cut′ or Keep |
| B-side (P←Q) r>R mirror bound under Keep | MISSING |
| m = ±1 in η_coup | NEW GAP (flagged to assembly) |
