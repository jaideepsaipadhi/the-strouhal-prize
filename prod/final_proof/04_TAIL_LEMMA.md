# 04 — Sectorial tail lemma (large harmonics)

This file is new (2026-09-26). It replaces the mean-flow version stated earlier the same day, which was wrong; see REFEREE_LOG.

## Setting

The linearisation at x̄ acts on velocity perturbations u(x, t), which are 2π/Ω-periodic in t:

  L u = ∂_t u + P[U·∇u + u·∇U] − νΔu,

where:
- U(x, t) is the time-periodic flow of x̄ (all harmonics, not only the mean);
- P is the Leray projection;
- div u = 0 and u = 0 on ∂B.

Let Q_{k₀} be the projection onto time harmonics with |k| ≥ k₀. The tail block is Q L Q.

## Constants of x̄ (sups over 𝒟 × 𝕋)

- C_U = sup|U|
- G = sup‖∇U‖_op
- s = sup max(0, −λ_min(sym ∇U))

## Lemma T

Suppose β := k₀Ω − G − C_U √(s/ν) > 0. Then for every u in range Q and every f = Q L u,

  ‖u‖_{L²(𝒟×𝕋)} ≤ (‖f‖/β) · ((c + √(c² + 4))/2)²,  with c = C_U/√(νβ).

## Proof

Let H be the time-Hilbert transform, e^{iks} ↦ −i sgn(k) e^{iks}. It maps range Q to itself isometrically, it is skew, and it commutes with P, ∇ and Q. Write x = ‖u‖ and a = ‖f‖.

1. **Energy pairing ⟨Lu, u⟩.**
   - ⟨∂_t u, u⟩ = 0.
   - ⟨P(U·∇u), u⟩ = ⟨U·∇u, u⟩ = 0. This uses div U = 0, u = 0 on ∂B and u ∈ H¹.
   - ⟨u·∇U, u⟩ = ⟨u, (sym∇U) u⟩ ≥ −s x².

   Hence ν‖∇u‖² ≤ a x + s x².
2. **Hilbert pairing ⟨Lu, Hu⟩.**
   - ⟨∂_t u, Hu⟩ = Σ_k |k|Ω ‖u_k‖² ≥ k₀Ω x².
   - ⟨−νΔu, Hu⟩ = ν⟨∇u, H∇u⟩ = 0, because H is skew.
   - |⟨U·∇u, Hu⟩| ≤ C_U ‖∇u‖ x.
   - |⟨u·∇U, Hu⟩| ≤ G x².
   - Hu is divergence-free and vanishes on ∂B, so P drops out.

   Hence k₀Ω x² ≤ a x + C_U ‖∇u‖ x + G x².
3. **Combine.** Insert the bound on ‖∇u‖ from step 1 and use √(p+q) ≤ √p + √q:

   β x ≤ a + C_U √(a/ν) √x.

   This is a quadratic in √x, and solving it gives the stated bound. ∎

## Referee notes

- **What is proved.** The lemma is PROVED in the L²(𝒟 × 𝕋) velocity norm.
- **Conversion to X.** The proof's X uses weighted sup/vorticity norms. The conversion needs the L² → weighted-sup factor of B_REDUCTION B4 (Agmon plus the energy chain, ~C_S C_ell C_W/ν, k-uniform). That conversion was accepted in structure in B round 2, but it has not yet been re-certified at ν = 2/65.
- **The inputs are sups of x̄.** C_U, G and s are exactly what FreeFEM's sups.edp measures (INDICATIVE); for the proof they must be certified from x̄.
- **Consequence for the certified core.** Rough radius-unit values (C_U ≈ 1.5, G ≈ 2–2.5, s ≈ 1, Ω ≈ 0.44) give **k₀ ≈ 25–30**. This is INDICATIVE, and it sets the size of the certified harmonic core in N5.1.
- **Why velocity form.** The vorticity form of this argument fails: ω ≠ 0 on the no-slip wall, so the pairing leaves the boundary term ν∮ω ∂ₙω̄. That is why the velocity form is used.
