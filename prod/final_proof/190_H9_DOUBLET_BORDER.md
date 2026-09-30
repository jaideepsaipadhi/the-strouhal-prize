# 190 — H9 closed structurally: the sin θ doublet border for the k = 0 data (Fix(S))

Setting: k = 0 data f = ∇·G on the exterior Ω = {r > 1}, G the Reynolds stress Σ_j v_j⊗v_{−j} plus the mean-flow couplings ũ⊗v + v⊗ũ
(all vanish on r = 1 by no-slip), decaying at infinity. ψ_f: Δψ_f = s := curl f = ∂₁∂_jG_{2j} − ∂₂∂_jG_{1j}, ψ_f(1) = 0, ψ_f → 0 (m ≠ 0).
Fix(S) (189 referee): at k = 0 only the odd-in-θ modes survive; the m = 0 constant and cos θ are killed; the only non-class tail is
the sin θ doublet (the quadrupole r^{-2} tail is in Y^{(0)}_α for α < 1, 188/189).

**Lemma 190-D (tail coefficient).** For the m = 1 sine mode, the exterior Dirichlet solution has tail ψ_f ~ c·sin θ / r with
  c(f) = −(1/2π) ∫_Ω s·h dA,  h := y(1 − 1/r²) = sin θ (r − 1/r)
(the Green's function with ψ(1) = 0 and decay: g(r, ρ) = −½(ρ − 1/ρ)/r for r > ρ). Checked numerically (BVP to R = 400, bump data):
ψ·r → −3.6002968868 vs formula −3.6002968850 (≈5e-10 rel).
Integrating by parts twice (boundary terms vanish: G = 0 on r = 1, decay at ∞; y is linear so ∇∇y = 0):
  c(f) = −(1/2π) ∫_Ω G : A∇∇q dA,   q := −y/r² = Im(1/z),  A = the fixed rotation pairing (Frobenius-isometric),
|∇∇q|_F = 2√2/r³ (harmonic; f″ = 2/z³). With the α = ½ weight: ‖∇∇q‖²_{L²(r^{-1}dA)} = ∫₁^∞ 8r^{-6}·r^{-1}·2πr dr = 16π/5, so
  **|c(f)| ≤ (1/2π)·√(16π/5)·‖r^{1/2}G‖_{L²(Ω)} = 0.50463·‖r^{1/2}G‖**  (exact constant; Frobenius Cauchy–Schwarz).

**Border.** Fix one compactly supported datum f_b = ∇·G_b (sin θ mode, G_b = 0 on r = 1, supported in r ∈ [2, 3]) with c(f_b) = 1. Write
f = f̃ + c(f)·f_b. Then c(f̃) = 0, so ψ_f̃ has no doublet tail and lies in Y^{(0)}_{1/2} (quadrupole tail r^{-2} is in the class), with
‖f̃‖ ≤ ‖f‖ + 0.50463·‖r^{1/2}G‖·‖f_b‖. The exterior inverse acts on the border by ONE fixed solve X̂₀ f_b (finite rank 1). In the
Newton–Kantorovich operator this is a rank-one exchange (like 116-B / the Ω column): one extra scalar unknown c and one extra row.

**Status.** H9 **CLOSED structurally** (exact tail formula, verified; exact border functional bound 0.50463; rank-1 border), modulo:
(i) the decay/vanishing hypotheses on G (no-slip at r = 1 is exact; decay at ∞ needs the far-wake decay citation / group A);
(ii) the whole-plane Mellin constant 1.6963 (188) is for R²; on the exterior with ψ(1) = 0 the map G ↦ ψ̃ picks up a boundary-harmonic
correction whose weighted norm is not yet bounded (OPEN, 1-D per mode);
(iii) one certified solve X̂₀ f_b (part of H1).

## Addendum — (ii) the exterior boundary correction for |m| ≥ 2
Extend G by 0 into the disk (G = 0 on r = 1, so ∇·G has no layer). Then ψ_ext = ψ_wp − h_c with ψ_wp = T G (whole plane, ‖T‖ = 1.6963 on
L²(|x|), 188) and h_c the decaying harmonic with h_c = ψ_wp on r = 1: h_c = Σ_m a_m r^{-|m|}e^{imθ}, a_m = ψ_wp,m(1).
- a_m = −(1/2|m|)∫₁^∞ s_m ρ^{-|m|}ρ dρ = −(1/(2|m|·2π))∫_Ω s·φ_m dA, φ_m = r^{-|m|}e^{imθ} (harmonic, conj-analytic); two integrations
  by parts (G = 0 on r = 1): |a_m| ≤ (1/(4π|m|))‖r^{1/2}G‖_{(m)}·‖∇∇φ_m‖_{L²(r^{-1}dA)}, |∇∇φ_m|_F = 2|m|(|m|+1)r^{-|m|-2},
  ‖∇∇φ_m‖² = 8π m²(m+1)²/(2m+3). So |a_m| ≤ (m+1)/√(2π(2m+3)) · ‖r^{1/2}G‖_{(m)} (G restricted to the angular modes m, m±2 that φ_m's
  Hessian sees).
- ‖r^{1/2} a_m r^{-|m|}e^{imθ}‖ = |a_m|√(2π/(2m−3)) (|m| ≥ 2), so per mode K_m = (m+1)/√((2m+3)(2m−3)): 1.134 (m=2), 0.770 (m=3), → ½.
- Each G mode feeds at most 3 values of m, and ±m pairs: ‖r^{1/2}h_c‖_{|m|≥2} ≤ √6·1.134·‖r^{1/2}G‖ = 2.78‖r^{1/2}G‖ (crude).
**⇒ for the |m| ≥ 2 part: ‖r^{1/2}ψ_ext‖ ≤ (1.6963 + 2.78)‖r^{1/2}G‖ = 4.48‖r^{1/2}G‖.** m = 0 is killed by Fix(S); m = 1 (sin θ):
ψ_ext,1 has zero tail after the border (c(f̃) = 0) — its weighted bound is a 1-D Green's-function computation (OPEN, finite).

## Referee 190 (supersedes the text above where they conflict)
- (1) Green's function and c(f) ACCEPT. (3) |∇∇q|_F = 2√2/r³, 16π/5, 0.50463, Frobenius–CS with A: ACCEPT.
- (2) ACCEPT with amend: the first boundary term ∮(∇·G)h vanishes because h = 0 on r = 1 (not because G = 0); the second ∮G·n∂h because
  G = 0. At infinity h ~ r, so the decay hypothesis must read **G = o(r^{-1}), ∇G = o(r^{-2})** — the group-A/far-wake citation must state this.
- (4) Constants ACCEPT; derivation AMEND: φ_m ≠ 0 on r = 1, so the chain must be read with s = the distributional curl div of the
  zero-extended G (layer on r = 1), i.e. a_m ∝ ⟨G, ∇∇φ_m⟩ directly. The Hessian of z̄^{−m} lives in a single angular mode, so √6 double-
  counts (√2–√3 suffices); 4.48 stays valid (conservative).
- (5) **"CLOSED" REJECTED → H9 REDUCED**: border functional exact (0.50463); |m| ≥ 2 exterior correction bounded (≤ 4.48 total);
  OPEN: the m = 1 weighted bound (the only live mode, 1-D), the decay citation (with the rates above), the certified solve X̂₀f_b.
- Wall: G = 0 on r = 1 holds for the Reynolds stress and ū⊗v + v⊗ū (factor v, no-slip) **in the lab-frame velocity**; it FAILS for a k = 0
  self-term written in the perturbation variable ũ₀ = u₀ − e₁ (= −e₁ on the wall). The k = 0 data must be written with the lab-frame mean
  velocity ū (ū = 0 on r = 1) in the flux, or the k=0×k=0 term handled by group A (r ≥ R₀) / the Dirichlet inner solve.
