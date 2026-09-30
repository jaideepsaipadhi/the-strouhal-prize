# 191 — H9 m = 1 bound (Hardy) and the H4′/H5/H8 loss factors

## 1. m = 1 (sin θ) weighted bound after the doublet border
With c(f) = 0 (190), the exterior Dirichlet solution's sin θ component is tail-free and depends only on data further out:
  ψ̃₁(r) = (1/2r) ∫_r^∞ s₁(ρ)(ρ² − r²) dρ = ∫_{|x|>r} s·φ_r dA,  φ_r = (1/2πr)(y − r²y/ρ²) (ρ > r), 0 otherwise.
φ_r is continuous at ρ = r with a kink: [∂_ρ φ_r] = (1/2πr)·2 sin θ. Two integrations by parts (G = 0 on r = 1 is not even needed here,
the support is ρ > r):
  ψ̃₁(r) = ∫_{ρ>r} G : A∇∇φ_r dA + ∮_{ρ=r} (G : A n⊗n)·(1/πr) sin θ ds  =: ψ_vol + ψ_circ.
- **Circle term.** |ψ_circ(r)| ≤ (1/π)∫|G(r,θ)||sin θ| dθ ≤ π^{-1/2}‖G(r,·)‖_{L²(dθ)}, so ‖r^{1/2}ψ_circ sin θ‖² = π∫ r²|ψ_circ|² dr
  ≤ ∫ r²‖G(r,·)‖² dr = ‖r^{1/2}G‖². **Constant 1.**
- **Volume term.** |∇∇(y/ρ²)|_F = 2√2/ρ³ (190), so |ψ_vol(r)| ≤ (r/2π)·2√2·√(2π)∫_r^∞ g(ρ)ρ^{-2} dρ = (2r/√π)∫_r^∞ gρ^{-2}dρ,
  g(ρ) := ‖G(ρ,·)‖_{L²(dθ)}. Dual Hardy ∫₀^∞ x^a(∫_x^∞ h)²dx ≤ (2/(a+1))² ∫ x^{a+2}h² (a = 4, h = gρ^{-2}):
  π∫ r²|ψ_vol|² dr ≤ 4·(2/5)²∫ρ²g² dρ = 0.64‖r^{1/2}G‖². **Constant 0.8.**
**⇒ ‖r^{1/2}ψ̃₁‖ ≤ 1.8·‖r^{1/2}G̃‖ (m = 1, after the border), exact constants.** Combined with 190 (|m| ≥ 2: 4.48; m = 0 killed by
Fix(S)): the tail-free exterior map G̃ ↦ ψ̃ is bounded on L²(|x|) by ≤ 4.48 + 1.8 = 6.3 (conservative, triangle over mode groups).
H9 weighted bounds: COMPLETE (modulo the decay citation and the certified X̂₀f_b).

## 2. The ×14 … ×200 losses of H4′/H5/H8 — avoidable
The weight r^α was introduced (187) to control the whole-plane Stokes-paradox log. In the hybrid design the region r ≥ R₀ = 200 is
group A's, so on the bounded annulus [1, R₀] no weight is needed: **take α = 0 on [1, R₀]** (plain H⁻¹ data / L² output) and group A's
similarity norm beyond. Then:
- H4′/H5/H8 on [1, R₀] are ordinary unweighted bounded-domain estimates: no R₀^α / R₀^{2α} factors. What remains is the trace at R₀
  (Ladyzhenskaya with a live trace needs an extension/cutoff constant + commutator terms — OPEN, standard).
- The Mellin constant 1.6963 (188), the doublet border (190) and the m = 1 bound above are only needed if weighted whole-plane data are
  used — i.e. they are the fallback if group A's matching (H3) fails; under the hybrid split their role is played by group A.
- The only α-dependent object left is the transmission at R₀ (H3): the inner unweighted trace/flux at r = R₀ must be put into group A's
  data norm (similarity weights at x ≈ R₀; bounded, R₀-dependent constant).
- The 188 weighted gluing σ₇ ≈ 80 is then not the relevant number; the unweighted σ₇ ≈ 21–24 (184) applies inside (to be re-measured on
  the R = 200 orbit).

## Status
| item | status |
|---|---|
| H9 (weighted route) | bounds COMPLETE: border 0.50463, m=1 1.8, |m|≥2 4.48 (exact constants); open: decay citation, X̂₀f_b |
| H4′/H5/H8 | losses REMOVED by α = 0 on [1, R₀]; remaining: trace/extension constants at R₀ (standard, OPEN) |
| I2 critical path | x̄ on r ≤ 200 (pod, running/queued) → H1 (inner k=0 inverse, [1,200]) + H3 (transmission to group A) |

## Referee 191 (supersedes the text above where they conflict)
- §1 ACCEPT (algebra (a), kernel/jump (b), constants 1 and 0.8 (c) verified). Add: |A n⊗n|_op ≤ 1 (A a rotation pairing), and the
  boundary term at infinity vanishes along a subsequence using ∫ρ²g² < ∞. (d) Output modes are orthogonal: the combined constant is
  √(4.48² + 1.8²) = **4.83** (not 6.3), applied to G̃ = G − c(f)G_b, so the final factor carries (1 + 0.50463‖r^{1/2}G_b‖).
- **§2 REJECTED as stated ("losses removed").** The unweighted inner problem on [1, R₀] DOES inherit the log growth measured in 186
  (+≈4 per unit log r; inverse norm finite but growing with R₀, ≈10 at R₀ = 200 by extrapolation), a transmission/DtN edge to group A
  feeds the m = 0, 1 far-field behaviour back into the inner inverse, and unweighted H⁻¹ → L² on an annulus of size R₀ carries
  R₀-growing Poincaré-type constants. The R₀^α losses are MOVED, not removed. Required: state/measure the R₀-dependence of the inner
  inverse on the R = 200 orbit. **The weighted route (188/190/191) stays LIVE, not a fallback.**
