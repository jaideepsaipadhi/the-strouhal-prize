# MID_TBM_MWEIGHT — B1/B2 with the (1+m²) φ-graph factor (middle item mid-tb-mweight, prefix mid_tbm_)
Pure mathematics. Only run: mid_tbm_check.py (sympy, about 1 s). It checks Th³D_θ²f = Th f'' − Th' f', Th³D_θf = Th²f', sup|m|/(1+m²) = 1/2, and the weight ordering (1+n)²(1+m²) ≥ (1+n)²+m² ≥ n|m|.
No MORNING_RUNS entry: no small run is certain to close a gap here. The direction to all workers is: hand over computation only when absolutely sure, with referee agreement, that it closes the gap.
Answers referee error 1 on MID_TRUNC_BDRY. It also fixes error 2 by adding the ρ_x > 1 hypothesis, and error 3 by adding hypothesis (S). Tags: PROVED, GIVEN, MISSING.

## 0. Norms (replace MID_TRUNC_BDRY §0 "Norms")
Let h_m := 1+m² and g_n := (1+n)². There are two admissible X weights:
- (M) multiplicative: w_{knm} = ρ_t^{|k|} ρ_φ^{|m|} ρ_x^n g_n h_m. This is the one the referee asked for.
- (A) additive: w^A_{knm} = ρ_t^{|k|} ρ_φ^{|m|} ρ_x^n (g_n + m²).
Since (1+n)²(1+m²) ≥ (1+n)²+m², w ≥ w^A. So (M) is the stronger X norm.

The Y weights are the SAME for both, and carry NO graph factor. The rows are the image of a second-order operator, so they lose the two derivatives:
- interior (C^{(2)}) row (k,j,m): v_{kjm} = ρ_t^{|k|} ρ_φ^{|m|} ρ_x^j;
- BC row ℓ of mode (k,m): ν_ℓ ρ_t^{|k|} ρ_φ^{|m|};
- scalar rows: ν_s.
Operator norms are ℓ¹_w → ℓ¹_v, taken as the max over columns of (Σ_rows v·|entry|)/w_col.

## 1. Redefined φ-constants [DEFINITION]
For p ∈ {0,1}:
  Λ̂_p := sup_{|k|<k₀, m′} (1+m′²)^{-1} Σ_{ℓ ∈ BC∪scalar rows of P} ν_ℓ |Λ^{(ℓ)}_{p;mm′}| ρ_φ^{|m|−|m′|}.
- Λ̌_p is the same expression, with rows restricted to |m| > M and columns to |m′| ≤ M.
- Λ^off_p is the same expression, with rows restricted to |m| ≤ M and columns to |m′| > M.
The factor (1+m′²)^{-1} is on the column side. The row side is the Y weight above, with no graph factor.

## 2. Finiteness for the cleared rows [PROVED]
Th = 1 − a cos φ gives ‖Th‖_ρ = 1 + aρ_φ and ‖Th′‖_ρ = aρ_φ.

Multiply the outer F row by Th³ (MID_TRUNC_BDRY §3 recommendation). By the sympy identities:

  Th³·Op_k = rs_k( Th³∂_ξ − Th³q₂ − tsin·Th²∂_φ − cc·(Th∂_φ² − Th′∂_φ) ).

Each term is (coefficient c_j(φ)) × ∂_φ^j. Its φ-matrix entry is (c_j)_{m−m′}(im′)^j. Also ρ^{|m|−|m′|} ≤ ρ^{|m−m′|}. So:

  Λ̂_0(F-row) ≤ ν_F Σ_j ‖c_j‖_{ρ_φ} · s_j,  with s_0 = 1, s_1 = 1/2, s_2 < 1 (s_j = sup|m′|^j/(1+m′²)),
  Λ̂_1(F-row) ≤ ν_F ‖rs_k Th³‖_{ρ_φ}.

These are finite whenever the c_j (cc, tsin, q₂, and their Th-products) have finite ℓ¹_{ρ_φ} norm. For c_j that contain 1/Th, this again requires ρ_φ < e^{α(R)}.

Without the (1+m′²)^{-1} factor, the j = 2 term gives sup_{m′} m′² = ∞. **This is exactly the point of referee error 1, and it is now resolved.**

- Wall rows ψ(−1) = 0 and ψ_ξ(−1) = 0 are m-diagonal with unit entries. They contribute ν_wall/(1+m′²) ≤ ν_wall.
- G row (Lam): its (1+m′²)^{-1}-weighted column sums are finite if |Lam_{mm′}| ≲ (1+m′²)·(decay in |m−m′|). The principal symbol is ~|m′|, so this is weaker than before. The values are still MISSING: they need the N2e enclosure.
- Λ^off and Λ̌ for the F row involve only |m−m′| ≤ deg of the coefficients, if those are trig polynomials. For c_j with a 1/Th factor, the tails are bounded by ‖Q_{>M−|m|}c_j‖_ρ, which is explicit from the β-series in MID_TRUNCATION §2.

## 3. Lemma B1^h (ℬ_bdry) [PROVED]
Hypotheses:
- (S) The scalar-row functionals are supported in P, i.e. they read only P-coordinates. This is referee error 3. Without (S), the |k| ≥ k₀ columns are not covered.
- ρ_x > 1. This is referee error 2: b_bdry must shrink with N for θ < 1.

Weight (M):
  ‖ℬ_bdry‖ ≤ max{ (Λ̂₀(N+2)^{−2} + (2/L)Λ̂₁) ρ_x^{−(N+1)},  Λ^off₀ + (2/L)Λ^off₁ }.
Weight (A):
  ‖ℬ_bdry‖ ≤ max{ (Λ̂₀ + (2/L)Λ̂₁) ρ_x^{−(N+1)},  Λ^off₀ + (2/L)Λ^off₁ }.

*Proof.* Take a Q-column (k,n,m′).
- |k| ≥ k₀: BC rows are k-diagonal, and by (S) the scalar rows are zero on this column. The contribution is 0.
- n > N and |m′| ≤ M: the column entry in row ℓ is Σ_p Λ^{(ℓ)}_{p;mm′}(±1)^{n+p}(2/L)^p n^{2p}. The ρ_t factors cancel. So the weighted column sum is
  ≤ [Σ_ℓ ν_ℓ|Λ_{0;mm′}|ρ^{|m|−|m′|} + (2/L)n² Σ_ℓ ν_ℓ|Λ_{1;mm′}|ρ^{|m|−|m′|}] / (ρ_x^n · weight),
  where weight = g_n h_{m′} (M) or g_n + m′² (A).
  - (M): ≤ (Λ̂₀ + (2/L)Λ̂₁n²)/(ρ_x^n g_n). Then g_n ≥ (N+2)² and n²/g_n < 1.
  - (A): use (X+Y)/(g_n+m′²) ≤ X/(1+m′²) + Y/g_n, which holds since g_n ≥ 1 gives g_n+m′² ≥ 1+m′² and g_n+m′² ≥ g_n. Put X = the p=0 sum and Y = the p=1 sum. Here Λ̂₁ may be defined with or without the column factor; without it is the sharper choice for (A).
- |m′| > M: the same computation, restricted to P-rows. That gives Λ^off at every n, and sup_n n²/g_n < 1. ∎

(The g_n = 1 variant (b) of MID_TRUNC_BDRY carries over unchanged, with the new Λ̂.)

## 4. Lemma B2^h (𝒞_bdry) [PROVED]
‖𝒞_bdry‖ ≤ max{ Λ̌₀ + (2/L)Λ̌₁, c_D^h }, for both weights.
- The ξ- and time-parts are 0, as before. This uses k-diagonality and (S).
- The φ-part: for P-columns, sup_{n≤N} n²/(ρ_x^n g_n) ≤ 1 and ρ_x^{−n} ≤ 1.
- c_D^h := ν_G‖Q_φ[R(sinθ + Λsinθ) + R s_src]‖_{ρ_φ} / w_D. The D column has X weight w_D = 1 (ASM_NORM), so c_D^h = c_D. It is GIVEN in closed form. ∎

## 5. Consistency with b_band, c_band, T1/T2, ASM_YNORM/ASM_NORM
1. **b_band, c_band [DEFINITION fixed].** These must be the max column sums with the SAME w (column) and v (row) as in §0. Weighted by w, the interior entries from ν∂_φ²-type terms, of size ~(c_j)_{m−m′}m′², give column sums ≤ Σ‖c_j‖s_j. So the band norms are finite and N-, M-uniform. This is **needed**: with the old weight they grew like M², which contradicts MID_TRUNCATION T3.5's "finite matrix norm" being bounded uniformly.
2. **T1 (R_K) [consistent].** R_K is a Y-quantity. Its row weight v has no graph factor, so T1's formula is unchanged. The factors ‖∇ψ̄_j‖, ‖∇ω̄_l‖ are ≤ ‖·‖_w, since |m| ≤ h_m and n ≤ g_n (per coordinate; mixed products are covered by w ≥ n|m|, as checked).
3. **T2 (E_coef) [consistent].** "Derivatives bounded by ‖x‖_X" needs weight ≥ |m|^j n^i for i+j ≤ 2 and the derivatives present, including ∂_ξ∂_φ in J(ψ,ω). The following inequalities make ε_c·‖x‖_X valid in both (M) and (A):
   - (1+n)² + m² ≥ n²;
   - (1+n)² + m² ≥ m²;
   - (1+n)² + m² ≥ n|m|.
4. **Inverse-side constraint [PROVED obstruction, important].** A_N, a_P, g_b, g_∂ and d must all be computed in the same (w, v). The ultraspherical/elliptic tail inverse gains the ADDITIVE symbol (~ n-graph + m²), not the product n²m². So d_{Y→X} is finite for (A) but NOT uniformly bounded for (M). Consider a mode with large n and large m: its (M)-weight is ~n²m², while the operator's image is only ~n²+m². The ratio is unbounded.
   **Recommendation: adopt weight (A) everywhere** (A_N, b, c, d, T1, T2, B1^h, B2^h). With (A), B1 loses only the harmless (N+2)^{−2} on Λ̂₀. If the referee insists on (M), d must be re-proved in (M), and I expect that to fail.
5. **ASM_YNORM/ASM_NORM [partial].** Neither conflicts with the coefficient norm:
   - ASM's X is a sum of Ŵ-weighted sup seminorms of ∇ψ, ∇ω, |k|ω and ω₀, plus the graph terms of §8.2. Y has no derivative weights (Y1–Y6). This matches the "graph on X, none on Y" pattern of §0.
   - Coefficient w (A) ⇒ sup|∂^αu| ≤ ‖u‖_w for |α| ≤ 2 in (ξ,φ), since |T_n| ≤ 1 and T_n′ ≤ n² ... [for the first ξ-derivative, sup|T_n′| = n² ≤ g_n: OK; for second, sup|T_n″| ~ n⁴/3 is NOT ≤ g_n].
   - So ℓ¹_w controls at most first derivatives in sup. That is enough for ASM a, b and d, which need ∇ψ, ∇ω and ω. ASM's graph terms (second order) are carried by the rows, not by sup.
   - The Ŵ weights, the Jacobian e^{−ξ} of ∇, and the time weight |k| (ASM d) are NOT in w. ASM d requires ρ_t^{|k|}|k|, so w needs a factor (1+|k|) on the ω-columns, and it has none now. **Required change: put (1+|k|) in the ω-column weight.** The ∂_τ entries ikΩ of ℬ, 𝒞 then give ≤ Ω per column, which is the same fix as for m² and is consistent with MID_TRUNCATION T3.5 ("|k|ρ^{|k|}").
   - The transfer constants E_ts/E_st are still MISSING.

## 6. Key facts
| item | status |
|---|---|
| Λ̂, Λ̌, Λ^off redefined with (1+m′²)^{-1}; finite for cleared F row, ≤ ν_F Σ‖c_j‖_ρ s_j (s = 1, 1/2, <1) | PROVED |
| B1^h (M): (Λ̂₀/(N+2)² + (2/L)Λ̂₁)ρ_x^{−N−1} ∨ (Λ^off₀ + (2/L)Λ^off₁); (A): same without 1/(N+2)² | PROVED under (S), ρ_x > 1 |
| B2^h: Λ̌₀ + (2/L)Λ̌₁ ∨ c_D | PROVED under (S) |
| b_band, c_band finite uniformly in M only with the m′² column factor | PROVED |
| (M) incompatible with a uniform tail inverse d; adopt (A) | PROVED obstruction (symbol count) / recommendation |
| ω-columns need a (1+|k|) factor to match ASM d | PROVED necessity |
| Lam constants, η_Λ, d_ξ, E_ts/E_st | MISSING |
