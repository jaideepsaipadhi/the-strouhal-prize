# SHARP_T1: sharpening the H¹ tail bound t₁ (item tail-sharp-t1, prefix stt_)

This item is pure mathematics. The only thing run was a few-second evaluation of the closed-form formulas below. **No MORNING_RUNS entry is proposed**: no small computation closes a gap here (see §6).
Tags: PROVED, GIVEN (inputs, unverified), ESTIMATED, ASSUMPTION, MISSING.

Setting and notation are as in SCHUR_TIMECUT §0–1.
- The operator is 𝒟 = Q(∂_t + A + 𝔅(t))Q on Ω_ext, over the harmonics |k| ≥ k₀. We write K = k₀Ω.
- For v ∈ QX with f = 𝒟v, we write x = ‖v‖, g = ‖∇v‖ and φ = ‖f‖. All norms are L²_t L²_x.
- The GIVEN inputs are from FF_CONSTANTS: Ω = 0.38249, ν = 0.04, a = 1.18, s = 3.175 and G_s = 2.84. They are Re_c mean-flow grid maxima, not sup_t over the orbit, so they are **not verified**. The coupling constants are s_c = 1.42 and a_c ∈ {0.2, 0.45}, also GIVEN.

The two basic inequalities were proved in SCHUR_TIMECUT §1 and checked by the referee:
- (E) ν g² ≤ G_s x² + φ x
- (T) K x ≤ φ + a g + s x

## 1. The sharp consequence of (E) and (T), and why Young loses (PROVED)

**Lemma 1.** Set W = K − s and b = a²/ν, and suppose W² > bG_s. Then
  x ≤ r₊ φ,  where r₊ = [2W + b + √((2W+b)² − 4(W² − bG_s))] / (2(W² − bG_s)),
  g ≤ t₁ φ,  where t₁ = √((G_s r₊² + r₊)/ν).

*Proof.* Take the case Wx > φ. Then (T) and (E) give (Wx − φ)² ≤ a²g² ≤ b(G_s x² + φx). This is a quadratic in r = x/φ, and r₊ is its larger root. If Wx ≤ φ, then r < 1/W ≤ r₊. The bound on g then follows from (E). This is FFT_TAIL Theorem T, re-derived here. ∎

**Optimality (PROVED).** The triple x = r₊φ, g = √((G_s x² + φx)/ν) satisfies (E) and (T) with equality. So **no combination of (E) and (T) can do better than Lemma 1**, whatever weight or k-dependent multiplier is used. This settles lever (b) of the item. The k-weighted combination is optimal exactly when it reproduces r₊, and the Young step in SCHUR_TIMECUT §1(iii) is a strict loss against it: a factor of 4.1 in t₀ and 3.5 in t₁ at k₀ = 45.

**Asymptotics.** For W ≫ √(bG_s),
  r₊ = 1/W + b/(2W²) + O(W^{-5/2}).
- The excess term b/(2W²) = a²/(2νW²) comes from bounding ū·∇v by a‖∇v‖ inside (T).
- It dominates 1/W until W > a²/(2ν) = 17.4, i.e. k₀ ≳ 54.
- Beating it requires information that is not contained in (E) and (T).

## 2. Lever (a): spatial localisation of G_s (PROVED as an implication; the input is MISSING)

**Lemma 2.** Let 0 < δ, and let G(x) = max(0, −λ_min(sym ∇ū)). Set
- G_BL = sup_t sup over {1 < r < 1+δ} of G,
- G_far = sup_t sup over {r ≥ 1+δ} of G,
- μ = G_BL (1+δ)(2δ/π)².

Then (E) holds with ν replaced by ν' = ν − μ and G_s replaced by G_far:
  (E') ν' g² ≤ G_far x² + φ x.

*Proof.*
- The stretching term satisfies −Re⟨v·∇ū, v⟩ ≤ ∫G|v|².
- On each ray, v(1, θ) = 0 by no-slip. The mixed Dirichlet–Neumann Poincaré inequality on an interval of length δ, with the weight r ∈ [1, 1+δ], gives ∫_{1}^{1+δ}|v|² r dr ≤ (1+δ)(2δ/π)² ∫_{1}^{1+δ}|∂_r v|² r dr.
- Finally, |∂_r v| ≤ |∇v|. ∎

Lemma 1 then applies with (ν', G_far) and b' = a²/ν'.
- Example: take G_BL ≤ G_s = 2.84 and μ = ν/4. This gives δ = 0.085.
- G_far = sup over r ≥ 1.085 is **MISSING**. No field data localise where G_s = 2.84 is attained, and it may be at the shoulder shear layer rather than at the wall.
- The ESTIMATED table below uses hypothetical values of G_far:

| G_far | k₀ = 36: t₀ / t₁ / θ | 45 | 60 | 80 |
|---|---|---|---|---|
| 0.25 | 0.66 / 5.1 / 3.8 | 0.39 / 3.8 / 1.7 | 0.21 / 2.7 / 0.73 | 0.13 / 2.1 / 0.35 |
| 0.5 | 0.74 / 5.8 / 4.9 | 0.42 / 4.1 / 2.0 | 0.22 / 2.9 / 0.79 | 0.13 / 2.1 / 0.37 |
| 1.0 | 1.0 / 8.2 / 9.5 | 0.48 / 4.9 / 2.7 | 0.24 / 3.1 / 0.93 | 0.13 / 2.2 / 0.41 |

In this table θ = (s_c t₀ + a_c t₁)² with a_c = 0.2, which is the SCHUR_TIMECUT §5 form under its ASSUMPTION g_i ≈ t_i.

Localisation helps mainly at k₀ ≤ 50, where the threshold W² > bG is active. It does not remove the b/(2W²) term of §1, because that term comes from a, not from G_s.

## 3. Lever (c): Neumann series around (∂_t + A), keeping the (ikΩ)⁻¹ factor (PROVED)

Let R₀ = (∂_t + A)⁻¹ on Q. It is diagonal in the harmonics, and A is self-adjoint and ≥ 0, with ‖∇w‖ = ν^{-1/2}‖A^{1/2}w‖. Spectral calculus gives
- ‖R₀‖ ≤ 1/K,
- ‖∇R₀‖ ≤ sup_λ √(λ/ν)/√(K²+λ²) = 1/√(2Kν).

Also ‖𝔅v‖ ≤ a‖∇v‖ + s‖v‖. Hence
  q := ‖Q𝔅R₀‖ ≤ s/K + a/√(2Kν).

If q < 1, then 𝒟 = (I + Q𝔅QR₀)(∂_t + A)Q is invertible, with the following bounds. This is also a second proof of surjectivity, valid for q < 1.
- ‖𝒟⁻¹‖ ≤ (1/K)/(1−q)
- ‖∇𝒟⁻¹‖ ≤ (1/√(2Kν))/(1−q)
- ‖ℬ_J𝒟⁻¹‖ ≤ (s_c/K + a_c/√(2Kν))/(1−q)

These bounds have exactly the model scale, up to the factor 1/(1−q).

With the GIVEN inputs, q < 1 only for K > 23.3, i.e. **k₀ ≥ 61**. At k₀ = 80, q = 0.86, and the bounds are worse than Lemma 1. They win only for k₀ ≳ 140. So lever (c) in norm form does not beat §1 in the range that matters. Its value is structural (see §5).

## 4. A lower bound: the model scale 1/√(kΩν) is not attainable (PROVED, given one decay hypothesis)

**Hypothesis (GIVEN).** ū(t) → e₁ and ∇ū(t) → 0 uniformly in t as |x| → ∞. This holds for the orbit if its harmonics decay, which is the X-norm setting of ASM §8.4.

**Lemma 3.** Set m(K) = min_ξ √((K − ξ)² + ν²ξ⁴). Then for every k ≥ k₀,
  ‖𝒟⁻¹‖ ≥ 1/m(kΩ),  and  ‖∇𝒟⁻¹‖ ≥ sup_ξ ξ/√((kΩ−ξ)² + ν²ξ⁴).

*Proof sketch.* This is a far-field quasimode.
- Take ψ = χ_R(x − x_R) e^{iξx₁}/ξ, a single harmonic k, with v = ∇^⊥ψ and x_R at distance R laterally, off the wake.
- (∂_t + e₁·∇ − νΔ)v has symbol ikΩ + iξ + νξ². Choosing the sign of ξ opposite to kΩ gives the modulus √((kΩ − |ξ|)² + ν²ξ⁴).
- The cutoff, (ū − e₁)·∇v, v·∇ū, the P_L commutator and the oscillatory harmonics of ū are all o(1)‖v‖ as R → ∞ with fixed ξ. The Q-projection is exact because v is a single harmonic.
- Since ξ can be taken up to ±kΩ, the gradient bound follows the same way. ∎

The lower bounds, in the same GIVEN units (only ν and Ω enter), compared with Lemma 1 and the model:

| k₀ | t₀ lower bound | Lemma 1 t₀ | 1/(kΩ) | t₁ lower bound | Lemma 1 t₁ | old t₁ (Young) | 1/√(kΩν) |
|---|---|---|---|---|---|---|---|
| 36 | 0.182 | 4.17 | 0.073 | 2.00 | 36.6 | 718 | 1.35 |
| 45 | 0.129 | 0.624 | 0.058 | 1.65 | 6.58 | 22.9 | 1.21 |
| 60 | 0.084 | 0.240 | 0.044 | 1.31 | 3.18 | 5.89 | 1.04 |
| 80 | 0.056 | 0.125 | 0.033 | 1.05 | 2.06 | 2.92 | 0.90 |
| 100 | 0.042 | 0.082 | 0.026 | 0.89 | 1.59 | 2.02 | 0.81 |
| 140 | 0.027 | 0.047 | 0.019 | 0.70 | 1.15 | 1.33 | 0.68 |

Conclusions:
- In the regime νkΩ < 1, i.e. k < 65, the true global tail norms are Oseen-limited. They are ≈ 1/(νK²) in L² and ≈ 1/(νK) in H¹, not 1/K and 1/√(Kν).
- At k₀ = 45, Lemma 1 is within a factor of 4.8 in t₀ and 4.0 in t₁ of the best possible **global** bound.
- The SCHUR_TIMECUT §5 target "t₁ ≈ 1.2 at k₀ = 45" is **false** as a global operator norm.
- Even with the sharpest possible global tail norms, the product-of-norms θ at k₀ = 45 is at least (1.42·0.129 + 0.2·1.65)² = 0.26 for a_c = 0.2, and 0.80 for a_c = 0.45.

## 5. What remains, and the right next lever

The quasimode of §4 lives where ū ≈ e₁ and ū_j (j ≠ 0) ≈ 0, so the loop ℬ_J𝒟⁻¹𝒞_J does not see it. 𝒞_J and ℬ_J are multiplications by ū_j and ∇ū_j, which decay. The only possible route to a sharp θ is therefore a **weighted** tail estimate:
- Bound ‖w_c ∇𝒟⁻¹ w_c‖, with w_c ≥ |ū_j| + |∇ū_j| localised near the body and the wake.
- The Oseen far field enters only through commutators [𝒟, w_c], which carry ∇w_c.

This is lever (c) with weights. It is MISSING. The norm-product bound cannot fall below the §4 floor.

## 6. Delivered bounds (PROVED given the inputs) and θ (ESTIMATED)

Bounds as functions of k₀, with W = k₀Ω − s and b = a²/ν:
- t₀(k₀) = r₊(W; b, G_s) from Lemma 1, and t₁(k₀) = √((G_s t₀² + t₀)/ν).
- Valid when W² > bG_s, i.e. k₀ ≥ 35 with the GIVEN inputs.
- Alternatively, Lemma 2's localised version, once G_far is supplied.
- For k₀ ≥ 61, the Neumann bounds of §3 also hold. Take the minimum of the two.

θ(k₀) = (s_c t₀ + a_c t₁)², under the SCHUR_TIMECUT §5 ASSUMPTION g_i ≈ t_i and with GIVEN inputs (ESTIMATED):

| k₀ | old θ (Young), a_c = 0.2 / 0.45 | θ from Lemma 1, a_c = 0.2 / 0.45 |
|---|---|---|
| 36 | 7.0e4 / 2.0e5 | 175 / 500 |
| 45 | 67 / 193 | 4.9 / 14.8 |
| 50 | 18 / 53 | 2.4 / 7.4 |
| 60 | 3.8 / 11.7 | 0.95 / 3.1 |
| 80 | 0.79 / 2.6 | 0.35 / 1.2 |
| 100 | 0.33 / 1.17 | 0.19 / 0.69 |
| 140 | 0.13 / 0.47 | 0.09 / 0.34 |

Closure (θ < 1) moves from k₀ ≈ 80 to **k₀ ≈ 60** for a_c = 0.2, and from about 110 to about 90 for a_c = 0.45. With a hypothetical G_far ≤ 0.5 (§2), it moves to about 55–60. Closure at k₀ ≈ 35–45 is **impossible** with any global tail norm (§4). It needs the weighted estimate of §5.

MORNING_RUNS: none. The only relevant evaluations are G_far and the sup_t constants on the orbit. Both need the spectral orbit, which does not exist, so no small run can close a gap now.
