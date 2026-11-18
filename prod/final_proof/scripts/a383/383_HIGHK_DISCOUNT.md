# 383 — Can the Y-norm discount high harmonics? (No: negative result, plus where the cost really sits)

Status: 2026-11-18. Self-refereed (§5). Setting as in 382 (Re = 65, ν = 2/65, Ω ≈ 0.44, ASM §8.2–8.3 norms).

## 0. Question
v99: the out-of-band residual enters Y at ≈ 4|F_{K+1}|, so K ≈ 18–22. Can a different harmonic weight discount the
residual at large k, so that a smaller K suffices?

## 1. Proposition A (intrinsic floor). Every admissible norm pays for the missing harmonic.

Let x̄ have degree K and let x* be the true orbit, with harmonic c*_{K+1} ≠ 0. Any NK proof that encloses x* in the ball
B(x̄, r) needs r ≥ ‖x* − x̄‖_X ≥ w^X_{K+1}|c*_{K+1}| (the X-weight of harmonic K+1 times that harmonic's spatial norm). By the
radii polynomial, r ≥ Y₀ (to leading order), with Y₀ ≈ ‖A F(x̄)‖_X ≈ ‖x* − x̄‖_X. So the residual floor is
the X-size of the omitted harmonic **in any norm**. A discount can only come from making w^X_k small for large k. ∎

## 2. Proposition B (X needs w_k ≳ |k|): the Ω-term forbids a discount

The phase/frequency unknown enters F through Ω∂_s ω. The quadratic part δΩ·∂_s h must satisfy ‖δΩ ∂_s h‖_Y ≤
C|δΩ|‖h‖_X. Per harmonic this reads |k|·w^Y_k ≤ C w^X_k. Submultiplicativity of the convolution (needed for the Reynolds-stress part of
Z₂) requires w^Y_{j+l} ≤ C' w^X_j w^X_l. In particular w^X must be submultiplicative up to a constant, so it **cannot decay
geometrically**: a weight ρ^{|k|} with ρ < 1 fails, because pairs (j, −l) with j, l → ∞ land at small k, where the ratio ρ^{−2l}
is unbounded. So Z₂ = ∞.

Two escapes, both priced:
- **(B1) Drop (1 + |k|) from Y only, keep it in X.** This is legal (the convolution bound only gets easier), but it changes nothing in
  Prop. A, because the floor is set by w^X. Gain: none.
- **(B2) Drop (1 + |k|) from X too, and control ∂_s through the graph norm** ‖𝓛₀ω‖_Y, with 𝓛₀,k = ikΩ − νΔ + ∂₁.
  Per harmonic, the multiplier ikΩ/(ikΩ + ν|ξ|² + iξ₁) peaks at ξ = (−kΩ, 0), where it equals 1/(νkΩ). So
  C_∂(k) = max(1, 1/(νkΩ)) = 74/k for k < 74 (ν = 0.0308, Ω = 0.44). The Ω-part of Z₂ then grows by up to ×74 (k = 1).
  Even with ×10 (k = 7), Y_max falls ×10, which costs log 10 / log(1/0.43) ≈ 2.7 harmonics. Dropping the weight saves
  log(1 + K)/log(1/0.43) ≈ 3.6 harmonics at K = 20. **Net ≈ +1 harmonic at best (IND)**, and that is before the sup-norm multiplier
  constant (whose kernel is only L¹ with logarithmic loss), which likely erases it.

**Conclusion: the high-k discount route is closed.** Z₂ and Y have to be paid in harmonics, at ≈ 0.82 harmonics per factor 2 of
Y_max. Constant-level improvements move K by about 1.

## 3. Where the compute actually is (from the ledger, not K_s)

The orbit degree K_s ≈ 20 is **not** the cost driver. Certification is (v16 and earlier, l.174–629):
- the coupled certified core is feasible only up to K ≈ 16–32;
- above that sit per-harmonic certified blocks, up to the threshold where a tail lemma takes over. That threshold is K_GP ≈ 287 (sup
  route, now **dead**, since the wall shear G_W ≈ 10–12 pushes it to ≈ 700–800), or the energy time tail at ≈ 60–190 harmonics;
- certinv2 costs ≈ 2.7–4.5 h per harmonic at n = 3.75e5, with cost ∝ n²·b.

So the certified band is ≈ 60–190 harmonics. It is set by **operator coupling** (wall shear G_W, |u₁|), not by the decay of x̄.
(This also corrects 382 §3: the 0.43 decay of the solution is not the coupling norm. The operator coupling is non-normal and much larger;
for example ‖∇(ikΩ − νΔ)⁻¹‖·|u₁| ≈ 3.52/√(νkΩ) is still > 1 at k = 120.)

**The binding constant is the wall shear G_W in the energy threshold kΩ ≳ sup|S| + ….** Every harmonic that a sharper threshold
removes saves ≈ 3–4 pod-hours of certification.

## 4. Candidate for 384: the no-slip wall lemma (not yet a win)

In ⟨(h·∇)U, h⟩ = ∫ h·S h, the wall shear sits in S_nt = ½∂_nU_t. For a solenoidal h with h = 0 on the wall,
h_n = −∫₀^d ∂_t h_t, so (Hardy) ‖h_n/d‖ ≤ 2‖∂_t h_t‖. Then

  |∫ 2S_nt h_n h_t| ≤ 4M‖∇h‖‖h‖,   M := sup d·|S_nt|,

so the large G_W is replaced by M (of order Gδ_BL/e ≈ 0.5 in the boundary layer). **But** absorbing the result into ν‖∇h‖² costs
4M²/ν ≈ 32–130, because ν is small. As written this is *worse* than G_W ≈ 11. The lemma helps only if the ‖∇h‖ factor is paid by
the k-gain (‖∇h‖ ≲ √(kΩ/ν)‖h‖ from the resolvent) instead of by ν. That trades the threshold kΩ > G_W for kΩ > 4M√(kΩ/ν), i.e.
kΩ > 16M²/ν, which is again worse. **Status: no gain found.** The wall layer is genuinely the hard part. A real improvement would have to
use the time-oscillation (the wall shear oscillates with harmonic k and partly cancels in the space-time pairing), which nobody has
attempted.

## 5. Self-referee
- Prop A: correct to leading order (the radii polynomial gives r ≈ Y₀/(1−Z₁)). The floor statement is about enclosing x*, and that is sound.
- Prop B: the multiplier peak 1/(νkΩ) is the exact sup of the symbol ratio over ξ ∈ ℝ² (at ξ₂ = 0, ξ₁ = −kΩ). The sup-norm
  (weighted) version is at least as large. The harmonic accounting (0.82 per factor 2, 3.6 for the weight) uses the 0.43 decay (IND).
- §3 numbers are quoted from the ledger (INDICATIVE there). §4 is a sketch with a negative conclusion, flagged as such.
- Verdict: **ACCEPT as a negative result.** 383 closes the "discount Y" lever and redirects effort to the certification band /
  wall shear.
