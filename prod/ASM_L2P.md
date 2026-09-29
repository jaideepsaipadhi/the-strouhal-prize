# ASM_L2P — norm conversion E_st, E_ts between the tail L²(τ;L²)/H¹ bound and the sup-Ŵ³ P-norm (asm-tailjoint-L2toP, prefix asm_l2p_)
Pure math. The only computation was a few-second evaluation of the closed forms in §4. No MORNING_RUNS entry: no computation was judged certain to close a gap. Standing directive (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small computation closes the gap.
Conventions: ‖q‖² = ∫₀^{2π}‖q(τ)‖²_{L²(D_R)}dτ = 2π Σ_k ‖q_k‖². Y1 = Σ_k ρ^{|k|} sup Ŵ³|g_k| (ASM_NORM, ASM_WNORM). N, g, F as in ASM_TAILJOINT. D_R = {1<r<R}, R=100.

## 1. E_st (P → tail data) is finite and explicit [PROVED]
Lemma 1. For g with harmonics in Y1, ‖g‖_{L²(τ;L²(D_R))} ≤ E_st ‖g‖_{Y1}, with E_st = √(2π)·‖Ŵ_h^{-3}‖_{L²(D_R)} ≤ √(2π)·√(3π/4) = √(2π)·1.535 = 3.85.
Proof. ‖g_k‖ ≤ ‖Ŵ^{-3}‖·sup Ŵ³|g_k|. Parseval gives ‖g‖² = 2πΣ‖g_k‖² ≤ 2π‖Ŵ^{-3}‖²(Σ_k sup Ŵ³|g_k|)² ≤ 2π‖Ŵ^{-3}‖²‖g‖²_{Y1}, since ρ ≥ 1. Since s_h ≥ 0, Ŵ_h² ≥ 1+r. So ‖Ŵ_h^{-3}‖² ≤ 2π∫₁^∞ r(1+r)^{-3}dr = 2π(1/2 − 1/8) = 3π/4. ∎
Q is an L²-orthogonal projector, both in time and in the physical-L² spatial truncation (the latter caveat is shared with round 6 and ASM_H4EXT). So E_st also bounds ‖Q𝒞h‖ given ‖𝒞h‖_{Y1}. With the wake-weight value ‖W^{-3}‖ = 0.584 (FFT_TAIL; floating-point quadrature, not rigorous), E_st ≈ 1.46.
If the τ-average normalization is used, drop the √(2π) factor.

## 2. E_ts as literally posed is INFINITE [PROVED]
(a) Spatially: H¹(D_R) ⊄ L^∞ in 2-D. Example: φ = χ(x) log log(e/|x−x₀|) with a cutoff χ, placed in any single harmonic with m>M, gives unbounded sup‖·‖/‖·‖_{H¹}. ℬq contains ū·∇ω_q, which needs ∇ω_q pointwise; that is two derivatives above the H¹ bound.
(b) In time: the ρ^{|k|} weight on Q_t (|k|≥k₀) cannot be controlled by any L²_τ-Sobolev norm when ρ>1.
So θ = E_ts E_st g_B b c d (ASM_SCHUR/SCHURE/K0PLAN) is ill-posed as written. It must be replaced by §3 or by the L²_V loop (§5).

## 3. Replacement: a bootstrapped composite E_ts^flux [PROVED given the named constants C_∞ and C_ell]
Observation 1 (finite band) [PROVED]. ℬ maps into rows |k|<k₀, and x̄ has harmonics |j|≤K. So ℬq depends only on q_k with k ∈ I := {|k| < k₀+K}, where the Q_t part lies in the band k₀ ≤ |k| < k₀+K and the Q_sp part at |k|<k₀. Hence |I| ≤ 2(k₀+K)+1. The ρ^{|k|} row weight is ≤ ρ^{k₀−1}. This is harmless only if ρ=1 or ρ−1 ≲ 1/k₀. **Flag: with ρ>1 the factor ρ^{k₀−1} enters E_ts.**
Observation 2 (flux form) [PROVED]. div ū_j = div u_q = 0, so ℬq = Σ_j ∇·(ū_j ω_{q,k−j} + u_{q,k−j} ω̄_j). Measure ℬ's output in a flux Y-component Y_flux = Σ_k ρ^{|k|} sup Ŵ²|F_k|, as ASM_K0N §5 already does for k=0 (row power 2). Then only ω_q and u_q are needed pointwise, not ∇ω_q:
  Ŵ²|ū_j ω_q| ≤ (sup Ŵ|ū_j|)·Ŵ_max·sup|ω_q|, and Ŵ²|u_q ω̄_j| ≤ sup|u_q|·Ŵ_max·sup Ŵ|ω̄_j|, with Ŵ_max = sup_{D_R}Ŵ_h ≤ √(2(1+R)) = 14.2.
  **Cost: the finite certificate must bound 𝒜⁻¹ from Y_flux-data (applied as ∇·F) to X at k≠0. That is a NEW certificate row (FFT_TAIL option ii).**
Lemma 2 (parabolic bootstrap, one step) [PROVED given H1–H2 of TAILJOINT]. From the tail equation, νΔq = Ω∂_τq + U·∇q + BS(q)·∇Ω̄ − f, and (T) of TAILJOINT gives Ω‖∂_τq‖ ≤ F + Ug + CN. Hence
  ‖Δq‖ ≤ L := (2/ν)(F + Ug + CN).
Lemma 3 (pointwise sum over I) [PROVED given C_∞]. Let C_∞ be a constant with sup_{D_R}|φ| ≤ C_∞‖φ‖^{1/2}(‖Δφ‖+‖φ‖)^{1/2} on the tail's boundary-condition class. This is Agmon plus H²-elliptic regularity, C_∞ = C_A C_ell^{1/2}. Then, by Hölder (Σa^{1/2}b^{1/2} ≤ (Σa)^{1/2}(Σb)^{1/2}) and Cauchy–Schwarz over I,
  S := Σ_{k∈I} sup|q_k| ≤ C_∞ √(|I|/2π) · √(N(L+N)).
A similar bound holds for sup|u_{q,k}|, with ‖∇ψ‖_{H²} ≤ C'‖ω‖_{H¹} (constant C'_∞; it uses g instead of L).
Theorem. With N ≤ d_Q F and g ≤ (√(G/ν)d_Q + √(d_Q/ν))F (ASM_TAILJOINT):
  ‖ℬ𝒟⁻¹f‖_{Y_flux} ≤ ρ^{k₀−1} Ŵ_max [β_u S_ω + β_ω S_u],
  S_ω ≤ C_∞ √(|I|/2π) · F · √(d_Q(d_Q + (2/ν)(1 + U ĝ + C d_Q))),  ĝ = √(G/ν)d_Q + √(d_Q/ν),
with β_u = Σ_j sup Ŵ|ū_j| and β_ω = Σ_j sup Ŵ|ω̄_j|. This composite plays the role of E_ts·b·d:
  θ ≤ [ρ^{k₀−1}Ŵ_max(β_u S_ω/F + β_ω S_u/F)] · a_flux · E_st · c_Y,
where a_flux = ‖𝒜⁻¹‖_{Y_flux→X} (NEW certificate row) and c_Y is the finite→tail coupling in Y1.

## 4. Indicative size (TAILJOINT inputs: k₀=72, k_min=22, d_Q=0.53, ν=0.04, U=1.18, G=2.624, C=3.24; K=10, so |I|≈164)
ĝ = 7.93; L/F = 604; S_ω/F ≈ 91·C_∞; times Ŵ_max: ≈ 1.3e3·C_∞. [INDICATIVE]
**Conclusion: the sup-norm route multiplies θ by about 10³·C_∞·β_u (C_∞ = O(1) on the annulus but not yet computed).** With K0PLAN's margins (g_B* = 0.02–0.1 at E=1), the sup-P-norm loop will NOT close. The losses come from the Ŵ_max = √(2(1+R)) weight mismatch, from |I|^{1/2}, and from the 1/ν in the bootstrap.

## 5. Recommendation [PROVED as a logical reduction; referee to confirm]
Close the Schur loop in L²_V/H¹_V norms (G9B §0: θ ≤ ‖𝒞P_B𝒜⁻¹P_Bℬ𝒟⁻¹‖_{L²_V}). There no sup norm appears, E_st = E_ts = 1, and the only transfer needed is the finite certificate's ‖P_B𝒜⁻¹P_B‖_{L²_V→H¹_V}, which is G9B's t_B (MISSING there too). The sup-Ŵ³ P-norm is then used only for the NK residual/Lipschitz steps, where §1 (E_st ≤ 3.85) is the only conversion needed, and it is in the harmless direction.

## Status
PROVED: E_st ≤ √(2π)·1.535 (Lemma 1). E_ts = ∞ as posed (§2). The finite-band and flux-form reductions. The bootstrap bound ‖Δq‖ ≤ (2/ν)(F+Ug+CN). The composite E_ts^flux formula.
MISSING: C_∞ (Agmon + H² regularity on D_R with the tail BCs, including DtN); C'_∞; a_flux (a new certificate row); β_u, β_ω from the orbit; ρ.
INDICATIVE: the ≈1.3e3·C_∞ size. It says the sup route is not viable, which supports §5.
