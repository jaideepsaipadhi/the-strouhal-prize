# MID_L1H — H⁻¹ → H¹ time-tail Lemma 1 via the time Hilbert transform

Middle team, item mid-lemma1-hilbert (prefix mid_l1h_). Pure mathematics. The only thing run was a one-line python evaluation of the closed-form constants.
Setting, notation and assumptions (O1)–(O2) are exactly those of MID_LEMMA1.md §0: a = sup|U|, G = sup|∇U|_op, G_s = sup max(0, −λ_min S), with ν, Ω, Q = Q_{k₀}, H = L²_σ, A = Stokes and B(t)v = (U·∇)v + (v·∇)U.

## 0. Norms
- V := H¹₀(D)² ∩ H, with the homogeneous norm ‖∇w‖ = ‖A^{1/2}w‖.
- Data norm: ‖f‖₋₁ := ‖A^{-1/2}Pf‖_{L²_T} = sup_{w∈L²(V)} Re⟨f,w⟩/‖∇w‖, the time-L² dual of V. This is the **homogeneous** H⁻¹ (no Poincaré inequality on the exterior).
- Solution space W_Q := Q{v ∈ L²(0,T;V) : ‖v‖ < ∞, ∂_t v ∈ L²(V')}, with norm ‖∇v‖ + ‖v‖ + ‖∂_t v‖₋₁.
- **Hilbert transform in t:** 𝓗v := Σ_k i·sgn(k) v_k e^{ikΩt}. It maps real fields to real fields, is an isometry on Ran Q (no k = 0), and is skew (𝓗* = −𝓗). It commutes with Q, P, A, ∇ and with any t-independent spatial operator, and ∂_t𝓗 = −|∂_t|.

## 1. Statement

**Lemma 1-H [PROVED].** Assume (O1)–(O2), G_s > 0, and m := k₀Ω − Y₀ > 0, with Y₀ = a√(G_s/ν) + G (the SAME Y₀ as in MID_LEMMA1). Put b := √(G_s/ν) + a/ν. Then 𝒟 = QLQ : W_Q → Q L²(V') is an isomorphism, and for f = 𝒟v:

    (i)   ‖v‖    ≤ C_s ‖f‖₋₁,   C_s := (b + √(b² + 4m/ν)) / (2m)
    (ii)  ‖∇v‖   ≤ K_∇ ‖f‖₋₁,   K_∇ := 1/ν + √(G_s/ν)·C_s
    (iii) ‖∂_t v‖₋₁ ≤ (1 + νK_∇ + 2aC_s) ‖f‖₋₁

**Lower bound [PROVED].** Under (O1)–(O2) alone, and for every k₀, ‖𝒟⁻¹‖_{H⁻¹→H¹} ≥ 1/ν, i.e. sup ‖∇v‖/‖𝒟v‖₋₁ ≥ 1/ν. At Re = 50 this is 25.

## 2. Proof of the a priori bounds
Write s = ‖v‖, g = ‖∇v‖, φ = ‖f‖₋₁. Since v and 𝓗v lie in Ran Q, we have ⟨f,w⟩ = ⟨Lv,w⟩ for w ∈ {v, 𝓗v}, just as in (2.1) of MID_LEMMA1. All pairings are V'×V pairings, so D(A) regularity is never used.

**(E) Energy.** Test with v. Here Re⟨∂_t v, v⟩ = 0 (Lions–Magenes, v ∈ L²V with ∂_t v ∈ L²V', periodic), ⟨(U·∇)v, v⟩ = 0, and Re⟨(v·∇)U, v⟩ ≥ −G_s s². This gives

    νg² ≤ φg + G_s s²   ⇒   g ≤ φ/ν + √(G_s/ν)·s.      (E)

To get (E), solve the quadratic in g and use √(x²+y²) ≤ x + y.

**(H) Hilbert pairing.** Test with 𝓗v ∈ L²V (‖∇𝓗v‖ = g and ‖𝓗v‖ = s). Harmonic by harmonic, the four terms are:
- ⟨ikΩv_k, i sgn(k) v_k⟩ = |k|Ω‖v_k‖². So Re⟨∂_t v, 𝓗v⟩ = ‖|∂_t|^{1/2}v‖² ≥ k₀Ω s².
- ⟨νAv_k, i sgn(k) v_k⟩ = −i sgn(k) ν‖∇v_k‖², which is purely imaginary. So Re⟨νAv, 𝓗v⟩ = 0.
- |⟨Bv, 𝓗v⟩| ≤ (a g + G s)·s. This is pointwise |U||∇v| + |∇U||v| followed by Cauchy–Schwarz, and it uses sup_t, as in round 7 lever (a).
- |⟨f, 𝓗v⟩| ≤ φ g.

Together these give

    k₀Ω s² ≤ φg + a g s + G s² = (φ + a s)·g + G s².      (H)

**Close.** Insert (E) into (H):

    k₀Ωs² ≤ (φ + as)(φ/ν + √(G_s/ν)s) + Gs²
          = φ²/ν + φ s·b + (a√(G_s/ν) + G)s².

So m s² − b φ s − φ²/ν ≤ 0, which gives (i). Then (E) gives (ii).

For (iii), use ∂_t v = f − νAv − QPBv. Since div U = div v = 0, B is in divergence form:
- (U·∇)v = div(U⊗v);
- (v·∇)U = div(v⊗U), because (v·∇)U_i = ∂_j(v_j U_i).

Hence ‖Bv‖₋₁ ≤ 2a s. Also ‖νAv‖₋₁ = νg. ∎

**Existence.** Use the method of continuity on 𝒟_τ = Q(∂_t + νA + τPB)Q : W_Q → QL²(V'):
- 𝒟_τ is bounded, uniformly in τ, because ‖PBv‖₋₁ ≤ 2a‖v‖.
- The constants for τB are (τa, τG, τG_s), each ≤ (a, G, G_s). The margin m(τ) ≥ m, and b(τ) ≤ b. C_s is increasing in b and decreasing in m, so the τ = 1 bounds hold uniformly in τ. As the referee noted for MID_LEMMA1, bound τG_s ≤ G_s directly; there is no need for Remark 4.2.
- 𝒟₀ is onto. Harmonic by harmonic, v_k = (ikΩ + νA)⁻¹f_k. The functional calculus gives ‖∇v_k‖ ≤ ν⁻¹‖f_k‖₋₁ and ‖v_k‖ ≤ ‖f_k‖₋₁ · sup_μ √μ/|ikΩ+νμ| ≤ ‖f_k‖₋₁/√(2ν|k|Ω).

So 𝒟₁ is onto, and injectivity follows from (i)–(ii). The Fix(S) restriction holds verbatim, as in MID_LEMMA1 §4.1. ∎

## 3. Proof of the lower bound 1/ν
1. On the exterior D, the Stokes operator A has spectrum [0,∞) (the domain contains arbitrarily large discs). So for every λ the spectral projection E[λ,2λ] ≠ 0.
2. Take w ∈ Ran E[λ,2λ], set v = Re(w e^{ik₀Ωt}), and put c := k₀Ω.
3. The functional calculus on that spectral window gives:
   - ‖∇v‖ ≥ √λ‖v‖;
   - ‖(∂_t + νA)v‖₋₁ ≤ sup_{μ∈[λ,2λ]} |ic + νμ|/√μ · ‖v‖ ≤ (ν√(2λ) + c/√λ)‖v‖.
4. Also ‖Bv‖₋₁ ≤ 2a‖v‖ by §2.
5. Hence

       ‖𝒟v‖₋₁/‖∇v‖ ≤ (ν√(2λ) + c/√λ + 2a)/√λ → ν√2   as λ → ∞.

6. With the window [λ, (1+ε)λ], the limit is ν√(1+ε).

So ‖𝒟⁻¹‖_{H⁻¹→H¹} ≥ 1/ν. ∎

## 4. Numbers [INDICATIVE]
The inputs are the same as in MID_LEMMA1 §6: ν = 0.04, a = 1.18, √(G_s/ν) = 8.1, Y₀ = 12.8 and Ω = 0.3825. They are not orbit sups, so every entry below is INDICATIVE. The same Y₀ also means the same k₀ threshold.

| k₀ | m = k₀Ω−Y₀ | C_s (L²) | K_∇ (H⁻¹→H¹) | old L²→L²: C_f/m | old L²→H¹: 8.1·C_f/m + 1/(2√(νG_s)) |
|---|---|---|---|---|---|
| 35 | 0.588 | 64.7 | 549 | 4.80 | 40.4 |
| 36 | 0.970 | 39.4 | 344 | 2.91 | 25.1 |
| 38 | 1.735 | 22.3 | 206 | 1.63 | 14.7 |
| 40 | 2.50 | 15.7 | 152 | 1.13 | 10.7 |
| 45 | 4.41 | 9.1 | 99 | 0.64 | 6.7 |

For comparison, the floor is 1/ν = 25. No H⁻¹→H¹ bound can be below it.

## 5. Verdict on MID_LEMMA1 §7 vs ROUTE_B_RESIDUAL round 7 (for ASM N5.3/N5.5)
1. **MID_LEMMA1 §7 is too pessimistic.** An H⁻¹ → H¹ tail isomorphism DOES hold, with the same k₀ condition k₀Ω > Y₀. It is obtained by the 𝓗-pairing, not the ∂_t-pairing. This confirms the referee's sketch.
2. **The round-7 constant "‖𝒟⁻¹‖_{H⁻¹→H¹} ≤ 1/μ, μ = k₀Ω − Y₀" is FALSE.**
   - It is refuted by §3: the true norm is ≥ 1/ν = 25, while 1/μ ≈ 1.03 at k₀ = 36. The error is dimensional, since H⁻¹ → H¹ always carries a factor of order 1/ν.
   - The correct export is K_∇ = 1/ν + √(G_s/ν)·C_s, which is ≈ 344 at k₀ = 36 (INDICATIVE).
3. **Recommended rewrite of ASM N5.3.** Export both forms and let N5.5 choose:
   - (L²) ‖𝒟⁻¹‖ ≤ C_f/(k₀Ω − Y₀), with graph bounds from MID_LEMMA1 (ii)–(iv);
   - (H⁻¹) ‖v‖ ≤ C_s‖f‖₋₁ and ‖∇v‖ ≤ K_∇‖f‖₋₁.
   Also replace "1/(kΩ − Y₀(1+δ))" and "1/μ".
4. **Trade-off for N5.5.**
   - With H⁻¹ data, 𝒞 (finite → tail) can be measured in divergence form: ‖Bw‖₋₁ ≤ 2a‖w‖, and similarly for the coupling products. This costs no derivative and no Bernstein √N_fin on that side.
   - The price is that ‖𝒟⁻¹‖ is ~14× larger in the ∇-norm than the L²-data version (344 vs 25 at k₀ = 36).
   - Which is better depends on ‖ℬ‖·‖𝒞‖ in each norm. That is an assembly decision, and both inputs are now PROVED as mathematics.
5. **Limitations.**
   - The data norm is the homogeneous H⁻¹. If the N5.5 coupling produces inhomogeneous H⁻¹ data, note that ‖·‖₋₁ is not bounded by the inhomogeneous norm on the exterior. Put the coupling in divergence form (as above), or use L².
   - The DtN/truncated-domain transfer inherits MID_LEMMA1 §5.3 (T1–T3). The referee rates it PLAUSIBLE, and it is not re-proved here.

## 6. Remains
- Rigorous a, G, G_s from the spectral orbit (tail_). These are the same inputs as MID_LEMMA1.
- The N5.5 norm choice, with both ‖ℬ‖‖𝒞‖ variants (asm_).

No MORNING_RUNS entry: nothing computational is needed to close this item.
