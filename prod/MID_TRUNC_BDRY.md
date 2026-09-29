# MID_TRUNC_BDRY: dense boundary rows in the T3/T4 truncation (middle item mid-trunc-bdry, prefix mid_tb_)

This file is pure mathematics. The only run was mid_tb_check.py (sympy, about 2 s). It checks three things:
- T_n → C^{(2)} has support {n, n−2, n−4};
- D² T_n = 2n C^{(2)}_{n−2};
- T_n′(±1) = (±1)^{n+1} n².
It also evaluates the few closed-form numbers below.
No MORNING_RUNS entry is proposed: no small run is certain to close a gap here.

It answers referee errors 1, 2 and 5 on MID_TRUNCATION. Errors 3, 4 and 6 are not addressed here.
Tags: PROVED, GIVEN, INDICATIVE, MISSING.

## 0. Setting (tau/ultraspherical form, fixed conventions)
- x ∈ [−1, 1], with ξ = L(1+x)/2. So d/dξ = (2/L) d/dx. The wall is x = −1 (r = 1) and the outer ring is x = +1 (r = R).
- Unknowns per (k, m): T-coefficients ψ_n, ω_n. Scalars: Ω, D, and the phase/amplitude unknowns.
- Rows per (k, m), for each unknown's equation:
  - interior C^{(2)} rows j = 0, 1, …;
  - boundary (BC) rows: ψ(−1) = 0 and ψ_ξ(−1) = 0 (wall, spec_core rows G, F at i = 0), and the outer G row (ψ_ξ + Λψ − forcing·D) and outer F row (Op_k ω) at x = +1.
  - The scalar rows (drag, phase, amplitude) are extra rows.
- **Galerkin cut:** P = {|k| < k₀, |m| ≤ M, n ≤ N} ⊕ scalars.
  - P-rows are the BC rows and scalar rows of P-(k, m), plus interior rows j ≤ N − 2. This square convention is standard for the tau method.
  - A BC row carries no n-index: it belongs to P if and only if its (k, m) ∈ P.
- **Norms.**
  - X column weight: w_{knm} = ρ_t^{|k|} ρ_φ^{|m|} ρ_x^n g_n, where g_n ≥ 1 is the ξ-graph weight (g_n = (1+n)² for the second-order graph norm).
  - Y weight on a BC row ℓ of mode (k, m): ν_ℓ ρ_t^{|k|} ρ_φ^{|m|}.
  - Operator norm ℓ¹_w → ℓ¹_v is the maximum weighted column sum.

## 1. ξ-bandwidth, corrected (referee error 1) [PROVED; sympy-checked support]
The coefficient of each interior term is a product: (metric coefficient, truncated as a PRODUCT at ξ-degree n_c) × (x̄-factor of ξ-degree ≤ N̄). So its ξ-degree is d := N̄ + n_c, not max(N̄, n_c).

Column support of the building blocks in C^{(2)}:
- S (conversion T → C^{(2)}): row j touches columns {j, j+2, j+4}.
- D² = 2n C^{(2)}_{n−2}: row j touches column j+2.
- S₁D (first derivative): row j touches {j+1, j+3}.
- Multiplication by a degree-d function: rows shift by up to ±d.

So interior row j touches columns [j − d, j + d + 4]. This gives:
- **ℬ_band** (interior P-rows j ≤ N−2, Q-columns n > N): columns n ≤ N + d + 2.
- **𝒞_band** (interior Q-rows j ≥ N−1, P-columns n ≤ N): rows j ≤ N + d.

Both extend **b_ξ = N̄ + n_c + 2** past the cut. This replaces T3.3. It agrees with §4's residual ξ-degree 2N̄ + n_c + 2.

## 2. Split ℬ = ℬ_band + ℬ_bdry, 𝒞 = 𝒞_band + 𝒞_bdry
ℬ_bdry and 𝒞_bdry are the parts coming from BC rows and scalar rows. The row sets are disjoint, so column sums add:

  ‖ℬ‖ ≤ ‖ℬ_band‖ + ‖ℬ_bdry‖,  ‖𝒞‖ ≤ ‖𝒞_band‖ + ‖𝒞_bdry‖.

**Structure of each BC row** [PROVED from the spec_core row definitions]. Each BC row is

  ℓ(u) = Σ_{p∈{0,1}} Σ_{m′} Λ^{(ℓ)}_{p; m m′} ∂_ξ^p u_{k m′}(s_ℓ),  s_ℓ = ±1.

It is diagonal in k. All rows are linear, time-independent and applied per harmonic, including Op_k.

In φ it is:
- diagonal for the wall rows;
- dense for the outer rows, which contain Lam and the D_θ = Th⁻¹∂_φ terms.

On a basis vector, ∂_ξ^p T_n(±1) = (±1)^{n+p}(2/L)^p n^{2p}. So |ℓ(e_{k n m′})| ≤ Σ_p |Λ^{(ℓ)}_{p; m m′}| (2/L)^p n^{2p}.

Define the weighted φ-column constants:

  Λ̂_p := sup_{|k|<k₀, m′} Σ_{ℓ ∈ BC∪scalar rows of P} ν_ℓ |Λ^{(ℓ)}_{p; m m′}| ρ_φ^{|m|−|m′|}.

The tail constants split this sum by where the rows and columns sit:
- Λ̌_p: same sum over Q-rows |m| > M and P-columns |m′| ≤ M;
- Λ^off_p: same sum over P-rows |m| ≤ M and Q-columns |m′| > M.

**Lemma B1 (ℬ_bdry, closed form) [PROVED].**
  ‖ℬ_bdry‖ ≤ max{ sup_{n>N} (Λ̂₀ + (2/L)Λ̂₁ n²)/(ρ_x^n g_n),  sup_{n≥0} (Λ^off₀ + (2/L)Λ^off₁ n²)/(ρ_x^n g_n) }.

In closed form:
- (a) If g_n = (1+n)²:
  ‖ℬ_bdry‖ ≤ max{ (Λ̂₀(N+2)^{−2} + (2/L)Λ̂₁) ρ_x^{−(N+1)},  Λ^off₀ + (2/L)Λ^off₁ }.
- (b) If g_n = 1, ρ_x > 1 and N+1 ≥ 2/ln ρ_x (so n²ρ^{−n} is decreasing):
  the first term is (Λ̂₀ + (2/L)Λ̂₁(N+1)²) ρ_x^{−(N+1)}.
  The second term is Λ^off₀ + (2/L)Λ^off₁ · 4/(e ln ρ_x)².

*Proof.*
- A Q-column is (k, n, m′) with |k| ≥ k₀, or n > N, or |m′| > M.
- If |k| ≥ k₀: BC rows are k-diagonal, so they hit no P-row.
- If n > N and |m′| ≤ M: the weighted column sum over P-BC rows is ≤ (Λ̂₀ + (2/L)Λ̂₁n²)/(ρ_x^n g_n), using ρ_t cancels.
- If |m′| > M: only the φ-off-diagonal entries reach P-rows, and they do so at every n. That gives the Λ^off term.
- For case (a), use n²/(1+n)² < 1 and (1+n)^{−2} ≤ (N+2)^{−2}. For case (b), use calculus. ∎

**Lemma B2 (𝒞_bdry) [PROVED].**
- The ξ- and time-parts of 𝒞_bdry are exactly 0: no BC row is in Q_ξ (BC rows have no n-index), and BC rows are k-diagonal.
- The remaining φ-part is a FINITE matrix: Q-rows with |m| > M, P-columns with n ≤ N, |m′| ≤ M, plus the D column. Its norm satisfies

  ‖𝒞_bdry‖ ≤ max{ sup_{n≤N} (Λ̌₀ + (2/L)Λ̌₁n²)/(ρ_x^n g_n),  c_D }.

  - With g_n = (1+n)², the first term is ≤ Λ̌₀ + (2/L)Λ̌₁.
  - c_D := ν_G ‖Q_φ[R(sin θ + Λ sin θ) + R s_src]‖_{ρ_φ} is the D-column tail. Its value is GIVEN, computable in closed form from the Fourier coefficients of sin(φ − a sin φ).
- The wall rows contribute nothing to 𝒞 and are m-diagonal. So they enter only through Λ̂ (ℬ). Scalar rows sit in P by convention and do not enter 𝒞.

**Consequence.** The claim "ℬ is a finite matrix" is false, as the referee said. ℬ = ℬ_band + ℬ_bdry, where:
- ℬ_band is finite;
- ℬ_bdry is a rank-≤#BC dense operator bounded by B1.

𝒞 IS finite: 𝒞_band plus the finite φ-part of 𝒞_bdry.

**Warning [PROVED].** With ρ_x = 1 and g_n = (1+n)², ‖ℬ_bdry‖ ≈ (2/L)Λ̂₁ = O(1). It does NOT get smaller as N grows. This is harmless for invertibility, because it only enters θ. But to make ℬ_bdry small, take ρ_x > 1. Examples of ρ_x^{−(N+1)}:
- 5.7e−4 for ρ_x = 1.2, N = 40;
- 2.0e−2 for ρ_x = 1.1, N = 40;
- 1.5e−5 for ρ_x = 1.2, N = 60.

## 3. φ-constants: when Λ̂, Λ^off, Λ̌ are finite [PROVED necessary condition; values GIVEN]
- The outer F row contains tsin·D_θ and cc·D_θ², with D_θ = Th(L)⁻¹∂_φ.
- Multiplication by Th⁻¹ has ℓ¹_{ρ_φ} norm ‖Th⁻¹‖_{ρ_φ}. From the exact series in MID_TRUNCATION §2, this norm is +∞ for ρ_φ ≥ 1/β(R) = e^{α(R)}.
- Values: 1/β = 1.381 at R = 25 and 1.254 at R = 100 (a(L) = 0.95 and 0.975).
- **So a necessary condition is ρ_φ < e^{α(R)}.**

The same strip width governs the conjugated DtN Λ_φ = C_a⁻¹ Λ_θ C_a. The map θ(φ) is an analytic diffeo on |Im φ| < α. So Λ^off and Λ̌ decay at best like e^{−(α − ln ρ_φ)M}. This decay rate is INDICATIVE; a proof would need a kernel estimate for the Oseen DtN, which is not done.

**Recommendation (design, for forward/nk_):** multiply the outer F row by Th(L)³. This is the same clearing as Lemma T2 and is legitimate because Th ≥ δ > 0. It makes the Op_k part φ-banded (width ≤ 3). Only Lam (G row) and the D-forcing then remain φ-dense. Λ̂, Λ^off, Λ̌ and c_D then come from finite sums plus the Lam tail. Lam must be supplied with interval enclosures by N2e (ff_/ccert_): MISSING.

The weight must absorb the m² from D_θ²: the X graph weight must contain (1+m²). Otherwise Λ̂ = ∞. The same holds for the n² of ∂_ξ, which is already absorbed via g_n.

## 4. Restated T3/T4
**T3′ [PROVED].**
- Time bandwidth: K.
- φ-bandwidth (interior, cleared): M̄ + 3.
- ξ-bandwidth: N̄ + n_c + 2.
- DF̃_c = interior-band part + BC/scalar part.
- ℬ = P_b ℬ_band + P_∂ ℬ_bdry, where P_∂ projects onto the BC and scalar rows of P. There are 4(2k₀−1)(2M+1) + #scalars of them: finite.
- 𝒞 = 𝒞_band + 𝒞_bdry. Both are finite matrices, supported on Q-rows within the band.

**T4′ [PROVED, conditional on the same inputs as T4].** Rename the inverse bound a → a_P (referee error 5). Inputs:
- A_N, Ã, δ_fin as before;
- g̃_b := ‖ÃP_b‖ and g̃_∂ := ‖ÃP_∂‖ (columns of Ã: finite);
- b_band, c_band: finite matrix norms;
- b_bdry from B1 and c_bdry from B2;
- ε_c. E_coef lives on the interior (cleared) rows only; the BC rows have exact coefficients except Lam, whose enclosure error is η_Λ (GIVEN, N2e);
- d and η_ext as before.

Set:
- a_N = ‖Ã‖/(1−δ_fin);
- κ = a_N(ε_c + η_ext + η_Λ) < 1;
- a_P = a_N/(1−κ);
- g_b = g̃_b/((1−δ_fin)(1−κ)) and g_∂ = g̃_∂/((1−δ_fin)(1−κ));
- G := g_b(b_band + ε_c) + g_∂(b_bdry + η_Λ);
- c′ = c_band + c_bdry + ε_c + η_Λ;
- θ = G·d·c′.

If κ < 1 and θ < 1, then DF̃(x̄) is invertible, with the ASM_SCHUR master formula for (a_P, G, d, c′).

*Proof.* As for T4. The only change is step 3: ℬ = P_bℬ_band + P_∂ℬ_bdry, which gives ‖𝒜⁻¹ℬ‖ ≤ g_b‖ℬ_band‖ + g_∂‖ℬ_bdry‖. Lemmas B1 and B2 bound the new pieces. ∎

**Note on a time-only split (the MID_DIVCERT/ASM variant).** With a time-only split, ℬ_bdry^ξ and ℬ_bdry^φ fall inside the P-block. Lemma B1 then bounds the (n > N, |m| > M) truncation defect of the finite section of 𝒜 instead of an entry of b. The formula is the same.

## 5. Key numbers
| quantity | value | status |
|---|---|---|
| ξ-bandwidth past the cut (ℬ and 𝒞) | N̄ + n_c + 2 | PROVED (sympy support check) |
| ∂_ξT_n(±1) | (±1)^{n+1}(2/L)n²; 2/L = 0.621 (R = 25), 0.434 (R = 100) | PROVED |
| ‖ℬ_bdry‖, g_n = (1+n)² | ≤ max{(Λ̂₀/(N+2)² + (2/L)Λ̂₁)ρ_x^{−N−1}, Λ^off₀ + (2/L)Λ^off₁} | PROVED |
| ‖𝒞_bdry‖ | ≤ max{Λ̌₀ + (2/L)Λ̌₁, c_D}; ξ- and time-parts = 0 | PROVED |
| admissible ρ_φ | < 1.381 (R = 25), < 1.254 (R = 100) | PROVED (necessary) |
| Λ̂, Λ^off, Λ̌, c_D, η_Λ at the actual Lam | — | MISSING (N2e / new build) |

## 6. What remains
1. Interval enclosure of the Fourier matrix of Lam (and of the Oseen DtN) in ℓ¹_{ρ_φ}, giving Λ̂, Λ^off, Λ̌ and η_Λ. This belongs to N2e (ff_/ccert_).
2. A proof of the e^{−(α−ln ρ_φ)M} decay of the conjugated DtN. It is INDICATIVE only.
3. The X-weight must carry (1+m²) and (1+n)². This must be checked against ASM_YNORM/ASM_NORM.
4. The ξ-tail block (P-(k,m), n > N) of QDF̃Q has NO BC rows. Its inverse bound d_ξ (the ultraspherical tail) is a separate lemma, not covered by MID_LEMMA1/COERCIVE: MISSING.
