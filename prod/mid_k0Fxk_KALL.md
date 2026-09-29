# mid_k0Fxk_KALL — T_A(k), T_B(k) for all k≠0 (item mid-k0Fx-kall)
Notation and majorants as in mid_k0Fx_EXTERIOR §3–5 (R=200, ν=0.04, a=12.5). The quantities b, δ, κ' and |β| are functions of κ=|k|Ω, with t=κ/ν.

## 0. Pointwise monotonicity in k fails
- Like C_grad (mid_k0F2 §0), the integrand of T_A and T_B contains κ' and |β|, and both grow with k.
- A crude ratio bound using only ρ ≥ 1 gives T_A(k) ≤ L0(k)·ΣP_j (see mid_k0Fxk_pieces.py). This bound reaches 50.7 at k=9, well above T_A(1)=19.9.
- The reason: the κ'K₁ piece carries a long-wake integral of order 1/δ. The ρ ≥ 1 bound cannot see that δ grows with k.
- That route is therefore abandoned. The block and tail lemmas below replace it.

## 1. Identity [PROVED]
Write β = a + w. Then β² = a² + it gives 2aw + w² = it. Taking the real part: δ(2a+δ) = (Im w)². Hence
  **κ'² = |w|² = 2bδ exactly**.
(Float check: residual 1e-14.) This refines the bound κ' ≤ |β| ≤ √2 b.

## 2. Lemma B (block majorant) [PROVED]
Every term of g₁ and g₂ is a product of:
- a polynomial in (κ', |β|) with nonnegative coefficients,
- a factor b^{-1/2}(1 or 1+1/(2bρ) or 1/(2bρ)), which is nonincreasing in b,
- e^{-δρ}, which is nonincreasing in δ,
- k-independent factors: Γ, e^{-ad}, and functions of ρ, d, s.
All four of b, δ, κ', |β| increase in κ (mid_k0Fo). Take any κ-block [κ₋, κ₊]. Evaluate the integrand with (κ', |β|) at κ₊ and (b, δ) at κ₋. The result majorises the integrand pointwise for every κ in the block. So its sup–integral T̂ bounds T_A and T_B on the whole block.
With the block [kΩ₋, kΩ₊], this covers the Ω-enclosure too.

## 3. Lemma L (closed-form tail, k ≥ K) [PROVED given the J constants]
Setup:
- On the circle, ρ ≥ 1.
- The factor 1/(2bρ) is at most ε := 1/(2a).
- κ' ≤ |β| ≤ √2 b₊, with b₊ := b(kΩ₊).
- Split the exponential: e^{-δρ} ≤ e^{-δ/2}·e^{-δ_Kρ/2} for δ ≥ δ_K.
Then:
  T_A(k) ≤ Ψ_A(k) := b₋^{-1/2} e^{-δ₋/2} [ (aε + (1+ε)√2b₊ + ν(2b₊² + √2a b₊/b₋ + 2√2b₊(1+ε))) J₁ + ((1+ε)√2b₊ + 2√2νa b₊) J_s + νa² J_ss + a J_d ]
  νT_B(k) ≤ Ψ_B(k) := ν b₋^{-1/2} e^{-δ₋/2} [ (aε + (1+ε)√2b₊) J₁ + (1+ε)√2b₊ J_s + a J_d ]
Here:
  J_w := sup_{|x|≥R} ∫_{|y|=R−1} Γ e^{-ad-δ_Kρ/2} √(π/2ρ) w ds / (2πν),  w ∈ {1, s, s², d/ρ}.
The J_w do not depend on k.

Ψ is nonincreasing in k [PROVED]:
- Write c = Ω₊/Ω₋ and S = √(a⁴+t²). Then b′(t) = t/(4bS), which gives db₊/db₋ = c²·bS/(b₊S₊) ≤ c².
- The bracket is a quadratic P(b₊) with nonnegative coefficients (the b₊/b₋ ≤ c term is absorbed in the same way). So d ln Ψ/db₋ ≤ −1/(2b₋) − 1/2 + 2c²/b₊ < 0, because b₊ ≥ 12.5 and c² ≤ 1.33.
- Also δ′ = b′.
- The float check "nonincreasing on k ∈ [40, 2·10⁴)" agrees.

## 4. Numbers [FLOAT: x-sup sampled on a 936-point (r,θ) grid near the wall, NY=12000; same C1 caveat as mid_k0Fx]
Script: mid_k0Fxk_block.py (about 16 s). Point values: mid_k0Fxk_table.py.

| Ω | k=1 | max over blocks k=2..39 | Ψ_A(40), Ψ_B(40) (J at δ₄₀/2) |
|---|---|---|---|
| 0.38249 exact | T_A 19.87, νT_B 0.680 | 18.38, 0.625 (at k=2) | 0.649, 0.0130 |
| [0.380, 0.437] | 20.82, 0.715 | 19.68, 0.674 (at k=2) | 0.713, 0.0140 |

Point table at Ω exact, T_A(k): k=2..6 gives 18.38, 15.12, 12.30, 10.31, 9.08; k=10 gives 6.77; k=20 gives 2.90; k=30 gives 0.92. These values decrease strictly for k ≥ 2 on the sample.

**Result:** sup_{|k|≥2} T_A(k) ≤ T_A(±1) and sup_{|k|≥2} νT_B(k) ≤ νT_B(±1), both on each Ω and on the whole Ω-interval. The float margin is 7% at k=2. The k-dependent bound usable in the harmonic sum is:
- the block value for k < 40,
- Ψ(k) for k ≥ 40, which decays like b^{3/2}e^{-δ/2}. δ grows like √(kΩ/2ν).
Negative k: every quantity depends on |k| only.

## 5. Status
- VERIFIED (proof): §1 identity, Lemma B, Lemma L, and the monotonicity of Ψ.
- ESTIMATED (float): every number in §4. The x-sup is sampled on a finite grid (the r-grid reaches only R+40). The Bessel majorants inherit mid_k0Fx caveat C2.
- For k ≥ 12 the sampled argmax moves toward θ ≈ 0.3 and below, so the grid reaches down to θ=0. The block values are still ≪ T(1).
- Remains:
  - interval evaluation with Lipschitz-in-x brackets. This is the same gap as mid_k0Fx C1 and has no design yet, so there is NO MORNING_RUNS entry.
  - a far-r analytic sup (r > R+40).
