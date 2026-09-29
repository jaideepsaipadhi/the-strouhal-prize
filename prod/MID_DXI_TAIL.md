# MID_DXI_TAIL: inverse bound d_ξ for the ultraspherical ξ-tail block (middle item mid-dxi-tail, prefix mid_dxi_)
This file is pure mathematics. Tags: PROVED, CONDITIONAL, ESTIMATED, MISSING.
Only runs (each a few seconds, sympy):
- mid_dxi_check2.py checks, for n = 4..11: D²T_n = 2nC_{n−2}, DT_n = C_{n−1} − C_{n−3}, T_n = ½[(C_n − C_{n−2})/(n+1) − (C_{n−2} − C_{n−4})/(n−1)], and xC_n = [(n+1)C_{n+1} + (n+3)C_{n−1}]/(2(n+2)). Here C = C^{(2)}. All four hold.
- mid_dxi_check.py gives multiplier column norms. These are INDICATIVE only.
No MORNING_RUNS entry: no small run is certain to close this gap. User direction, relayed to all 15: hand over computation only when absolutely sure, with referee agreement, that the small computation will close the gap.

Setting: MID_TRUNC_BDRY §0 and MID_TBM_MWEIGHT §0. The block is 𝒯 := Q_ξ DF Q_ξ. Its columns are (κ, n) with κ = (field, k, m) ∈ P and n > N. Its rows are the interior C^{(2)} rows (κ, j) with j ≥ N−1. It has no BC rows. D² maps column n to row n−2, so the block is square in its index pattern.

## D0. With the current Y weights, d_ξ = ∞ [PROVED]
Use the MID_TBM Y weight v_j = ρ_x^j (no graph factor) and the X weight g_n = (1+n)². Suppose every coefficient multiplier has a finite Y→Y norm (Lemma D2(a) proves this for entire coefficients). Then

  ‖𝒯 e_{κn}‖_Y / ‖e_{κn}‖_X ≤ [2n(2/L)²·μ₂ + O(1)]·ρ_x^{−2}/(1+n)² → 0.

So ‖𝒯⁻¹‖ ≥ c·n for every n, and d_ξ = ∞. The cause: in ℓ¹ over C^{(2)}, the operator D² gains only a factor n. The boundary evaluation ∂_ξT_n(±1) grows like n², which is why B1 needs g_n ~ n².
**Fix [PROVED to be consistent]:** give the interior Y rows the weight v_j = ρ_x^j (j+2). Keep g_n = (1+n)² and the BC-row weights as they are, so B1/B2 of MID_TBM are unchanged. c_band and the residual weights change by the factor (j+2). This affects the other middle items (MID_TBM §0, MID_TB_THETA S): FLAG.

## D1. Tail rows must be uncleared; the mixed system is equivalent [PROVED]
In the cleared rows F̃, the ξξ coefficient is Th³ (times ν for ω). At R = 100 it varies by about 10³. A constant principal part therefore cannot dominate it. In the uncleared rows F (ψ row r²(Δψ+ω), ω row e^{2ξ}·ω-equation), the mapped Laplacian is
  r²Δ = D_ξt² + D_θ², with D_ξt = ∂_ξ + c∂_φ, c = a′sinφ/Th, D_θ = Th⁻¹∂_φ,
  D_ξt² + D_θ² = ∂_ξ² + 2c∂_ξ∂_φ + (c² + Th⁻²)∂_φ² + (c_ξ + cc_φ − a sinφ Th⁻³)∂_φ.
So the ξξ coefficient is exactly 1 (ψ row) or −ν (ω row).
**Lemma D1.** Pose G(u) := [BC and scalar rows; P_int Th³F; Q_int F]. Then G(u) = 0 ⇔ F(u) = 0 (together with the BC and scalar rows).
*Proof.* Suppose Q_int F = 0. Then F lies in the span of {C_j(x)e^{imφ}e^{ikτ} : (k,m) ∈ P, j ≤ N−2}. The C^{(2)} coefficient of row j is ⟨·, C_j⟩_w / h_j, with w = (1−x²)^{3/2}, and the Fourier coefficients are L² projections. So P_int(Th³F) = 0 gives ⟨Th³F, φ⟩ = 0 for every φ in that span. Take φ = F: then ∫ Th³|F|² w dx dφ dτ = 0, and Th ≥ δ_min > 0, so F = 0. ∎
NK may therefore keep the cleared, banded P-rows (Lemma T2) and use uncleared Q-rows. Cost: the Q-rows then carry the β^{|m|} tails of 1/Th. These enter 𝒞 and the φ-tail block, not 𝒯.

## D2. Conditional Neumann bound for d_ξ [PROVED, conditional on q < 1]
Weights: X uses w_n = ρ_x^n(1+n)² (times the κ weight). Y interior uses v_j = ρ_x^j(j+2) (times the κ weight). χ := (ρ_x + ρ_x⁻¹)/2 and σ := χ + √(1+χ²).
(a) Multipliers. From the xC_n identity, multiplication by x has Y→Y column sums (n+1)(n+3)/(n+2)²·χ ≤ χ. The absolute coefficient sum of T_k is at most σ^k. For a matrix-valued coefficient f(x) = Σ f̂_k T_k(x), acting on κ ∈ P, this gives
  μ(f) := ‖M_f‖_{Y→Y} ≤ Σ_k ‖f̂_k‖_κ σ^k,
where ‖·‖_κ is the weighted ℓ¹ column norm over κ. This is finite for entire f (a(ξ) = 1 − ¼e^{−ξ/2} is entire). It is crude: for k ≤ 5 the true values are ≤ 1.6 (INDICATIVE), not σ^k.
(b) Write 𝒯 = Δ₀ + R, with Δ₀ = diag_f(s_f)(2/L)²QD²Q, s_ψ = 1, s_ω = −ν, and R = Q[M_{R₁}·(2/L)S₁D + M_{R₀}S]Q. R₁ and R₀ collect all remaining terms, with the φ- and k-derivatives as the factors im and ik (|m| ≤ M, |k| < k₀). These include the linearised advection J(ψ̄,·) and J(·,ω̄), e^{2ξ}Ωik, and the ψ-row coupling e^{2ξ}ω. Compression by Q only lowers norms.
(c) Explicit constants (n > N ≥ 2):
  d̂ := ‖((2/L)²QD²Q)⁻¹‖_{Y→X} = ρ_x²(L/2)²(N+2)²/(2(N+1)²),
  s₁ := ‖Q(2/L)S₁DQ‖_{X→Y} ≤ (2/L)(ρ_x⁻¹ + ρ_x⁻³)/(N+2),
  s₀ := ‖QSQ‖_{X→Y} ≤ [(N+3)/(N+2) + ρ_x⁻²(2N+1)/N + ρ_x⁻⁴]/(2(N+2)²).
(d) **Lemma D2.** Row-scale by s_f⁻¹ and set q := d̂·(μ̃₁s₁ + μ̃₀s₀), where μ̃_p := μ(diag(s_f⁻¹)R_p). If q < 1, then 𝒯 is invertible and
  **d_ξ := ‖𝒯⁻¹‖_{Y→X} ≤ d̂·max(1, ν⁻¹)/(1−q)**.
*Proof.* 𝒯 = Δ₀(I + Δ₀⁻¹R), and ‖Δ₀⁻¹R‖_{X→X} ≤ q by (a)–(c). Apply a Neumann series. ∎

## D3. Size of q at the operating point [ESTIMATED; NOT a proof]
Take ν = 0.04 (Re = 50 on the diameter, r = 1), R = 100, L/2 = 2.30, ρ_x ≈ 1, M = 48 and N ~ 50. Then d̂ ≈ 2.7 and s₁ ≈ 0.87/N. Two terms dominate:
- (i) Advection in the ω row, ~ e^{ξ} ≤ R, divided by ν. This gives q₁ ≈ 2.7·0.87·(R/ν)/N ≈ 6·10³/N.
- (ii) The map anisotropy term ν(c² + Th⁻²)m² divided by ν, with Th⁻² ≤ (1−a)⁻² ≈ 1.6·10³ and m² ≤ M². This gives q₀ ≈ 2.7·1.6·10³·M²·s₀ ~ 10⁷/N².
So q < 1 needs N ≳ 10³–10⁴. **At realistic N, the Neumann route FAILS by a factor of about 100.** This is not an artefact of the crude μ: (i) is the cell Péclet number R/ν of the outer ring, and (ii) is the M/δ_min resolution scale of the wake map. Term (ii) has the same sign as ∂_ξ² (it is elliptic), and an ℓ¹ Neumann series discards that. A coercive argument would not.

## Status / what remains
- PROVED: D0 (d_ξ = ∞ in the current Y weights, and the (j+2) fix), D1 (mixed cleared/uncleared system is equivalent), D2 (explicit conditional bound).
- ESTIMATED: D3. q ≫ 1 at N ~ 50, so d_ξ is **NOT established** at the operating point.
- MISSING: a non-perturbative principal part. Options:
  - (A) A rigorously inverted finite ξ-extension N < n ≤ N₂, with N₂ ~ 10³. This is too large for 2 CPUs with |P| ~ 10³, so it is not proposed.
  - (B) Put the advection and φφ terms into the principal part and invert through an energy/coercive estimate (MID_COERCIVE style), then transfer to ℓ¹ graph norms. The transfer constants are MISSING.
  - (C) A different ξ-coordinate or a boundary-layer weight that reduces R/ν. This is a design change for spec_/nk_.
