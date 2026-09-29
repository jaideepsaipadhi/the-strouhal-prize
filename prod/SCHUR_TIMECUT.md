# SCHUR_TIMECUT: the Route B time-harmonic Schur closure, rewritten (item schur-timecut, prefix stc_)

This item is pure mathematics. The only thing run was one evaluation of the closed-form formulas in §5, which took a few seconds. **No MORNING_RUNS entry is proposed**, because no small computation is certain to close a gap (see §7).
It replaces Round 7 items 9–10 of ROUTE_B_RESIDUAL.md for the **time** cut only, and answers AUDIT F2 and N5(1,2,4).
Tags used: PROVED, GIVEN(inputs), ESTIMATED, MISSING.

---

## 0. Setting and what changes from Round 7

We linearise about the orbit x̄ (period 2π/Ω, harmonics |j| ≤ N̄ = 8), in velocity form on the **full exterior domain** Ω_ext = ℝ² \ B₁, with no-slip at r = 1 and decay at infinity.
- DF v = ∂_t v + A v + 𝔅(t) v.
- A = −ν P_L Δ is the exterior Stokes operator: self-adjoint and ≥ 0, with ⟨Av, v⟩ = ν‖∇v‖².
- 𝔅(t)v = P_L(ū(t)·∇v + v·∇ū(t)), where ū = Σ_{|j|≤8} ū_j e^{ijΩt} and ū_0 → e₁ at infinity.

Notation for the split:
- P = harmonics |k| < k₀ (plus the border scalars Ω and D). This is the finite part.
- Q = harmonics |k| ≥ k₀. This is the tail.
- J = {k₀−8, …, k₀−1}, and its mirror image. This is the corner. E is the injection of J into P.
- The blocks are 𝒜 = PDFP, ℬ = PDFQ, 𝒞 = QDFP, 𝒟 = QDFQ.

**Band structure (PROVED).** ū_j shifts a harmonic by j, and |j| ≤ 8. Therefore:
- ℬ = E ℬ_J: ℬ takes values only in the J rows.
- 𝒞 = 𝒞_J Eᵀ: 𝒞 reads only the J columns.
- Tail harmonics k ≥ k₀ couple only to k' ≥ k₀−8 > 0, so the positive and negative ladders decouple. We work on the complex positive half-ladder. The conjugate half follows by symmetry.

**Correction of Round 7 (AUDIT F2 is confirmed).** ‖𝒞‖ is not tail-small. For example, 𝒞_J contains ū₁·∇ + (·)·∇ū₁ with |ω̄₁| ≈ 1.25, which is O(1). The same holds for ℬ_J. The Round-7 closure ("𝒞 tiny") is withdrawn.

## 1. Tail lemma with time-dependent coefficients: lower bound (PROVED, given the constants)

Inputs, GIVEN from the orbit and taken as sup over t (not over the mean flow):
- a = sup_t ‖ū(t)‖_∞
- s = sup_t ‖∇ū(t)‖_{∞,op}
- G_s = sup_{t,x} max(0, −λ_min(sym ∇ū))

Define Y₀ = s + a·√(G_s/ν).

Norms: ‖·‖ is L²(0,T; L²(Ω_ext)), which by Parseval is ℓ² over the harmonic ladder. For v ∈ QX (defined in §2), let f = 𝒟v = Q DF v.

**(i) Energy.** Take Re⟨f, v⟩. Q and P_L drop out because v ∈ Q L²_σ.
- Re⟨∂_t v, v⟩ = Σ Re(ikΩ)|v_k|² = 0.
- Re⟨ū·∇v, v⟩ = 0, because div ū = 0, v = 0 on r = 1, and v decays. This is the point of N5(1): no DtN boundary term appears, because the tail lives on all of Ω_ext.
- The result is ν‖∇v‖² ≤ G_s‖v‖² + ‖f‖‖v‖.

**(ii) ∂_t-pairing.** Take Re⟨f, ∂_t v⟩.
- The A-term is Re Σ_k (−ikΩ)⟨Av_k, v_k⟩ = 0, since ⟨Av_k, v_k⟩ is real. This holds for each harmonic; no "d/dt over a period" argument is needed.
- ‖𝔅v‖ ≤ a‖∇v‖ + s‖v‖. The sup_t enters only here, and this is exactly the time-dependent version that NIGHT_LOG lists as open.
- The result is ‖∂_t v‖ ≤ ‖f‖ + a‖∇v‖ + s‖v‖. On QX, ‖∂_t v‖ ≥ k₀Ω‖v‖.

**(iii) Combine.** Use √(x+y) ≤ √x + √y and Young's inequality with ε > 0. For k₀Ω > Y₀ + ε:

  ‖v‖ ≤ t₀‖f‖,  with t₀ = (1 + a²/(4εν)) / (k₀Ω − Y₀ − ε),
  ‖∇v‖ ≤ t₁‖f‖,  with t₁ = √((G_s t₀² + t₀)/ν).

**(iv) Graph norm.**
- ‖∂_t v‖ ≤ (1 + s t₀ + a t₁)‖f‖.
- ‖Av‖ ≤ ‖f‖ + ‖∂_t v‖ + ‖𝔅v‖ ≤ 2(1 + s t₀ + a t₁)‖f‖.

This reproduces the FF_CONSTANTS formula, which was derived there for steady U. It is now proved for the orbit's U(t) on Q, and the Q-projection causes no loss.

## 2. Surjectivity of 𝒟 (PROVED; answers N5(2))

Spaces:
- QX = {v ∈ Q L²(0,T; L²_σ) : ∂_t v, Av ∈ L²}, with norm ‖v‖_X = ‖v‖ + ‖∂_t v‖ + ‖Av‖.
- QY = Q L²(0,T; L²_σ).

Homotopy: 𝒟_σ = Q(∂_t + A + σ𝔅)Q for σ ∈ [0, 1].

1. **Each 𝒟_σ is bounded X → Y.** We have ‖𝔅v‖ ≤ a‖∇v‖ + s‖v‖ and ν‖∇v‖² = ⟨Av, v⟩ ≤ ‖Av‖‖v‖. The map σ ↦ 𝒟_σ is continuous in operator norm.
2. **The a-priori bound is uniform in σ.** Replacing 𝔅 by σ𝔅 replaces (a, s, G_s) by (σa, σs, σG_s). Then t₀, t₁ and the §1(iv) constants are monotone in σ, so they are bounded by their σ = 1 values: ‖v‖_X ≤ C_X ‖𝒟_σ v‖ with C_X = 1 + t₀ + 3(1 + s t₀ + a t₁).
3. **𝒟_0 is onto.** Its inverse acts harmonic by harmonic as (ikΩ + A)⁻¹. Because A is self-adjoint and ≥ 0, the spectral theorem gives:
   - ‖(ikΩ + A)⁻¹‖ ≤ 1/(kΩ)
   - ‖ikΩ (ikΩ + A)⁻¹‖ ≤ 1
   - ‖A (ikΩ + A)⁻¹‖ ≤ 1

   So 𝒟_0⁻¹ : Y → X is bounded.
4. **Method of continuity** (Gilbarg–Trudinger, Thm 5.2): 𝒟_1 = 𝒟 is onto. With (iii), 𝒟 is an isomorphism QX → QY with ‖𝒟⁻¹‖_{L²→L²} ≤ t₀ and ‖∇𝒟⁻¹‖ ≤ t₁.

Hypotheses used, all standard: ū ∈ L^∞_t W^{1,∞}_x with div ū = 0; ū = 0 on r = 1; the exterior Stokes operator is the Friedrichs extension. The tail needs **no DtN and no R**. The truncation R enters only through how the corner functions are extended beyond r = R (§4).

## 3. Closure formula: only the corner of 𝒜⁻¹ enters (PROVED)

Given 𝒜 invertible, let G = Eᵀ𝒜⁻¹E (the J×J corner of the finite inverse). Then:

  𝒮 = 𝒟 − 𝒞𝒜⁻¹ℬ = 𝒟 (I − 𝒟⁻¹ 𝒞_J G ℬ_J).

So DF is invertible if

  **θ := ‖ℬ_J 𝒟⁻¹‖_{L²→L²} · ‖𝒞_J G‖_{L²→L²} < 1**,

where both factors are measured with L² velocity forcing as the data norm. The loop runs corner data → G → 𝒞_J → 𝒟⁻¹ → ℬ_J. With the corner forcing norm Y_c = L², the corner solution norm X_c = (‖x‖, ‖∇x‖), and the tail norms from §1, the factors are bounded by

  ‖ℬ_J 𝒟⁻¹‖ ≤ a_c t₁ + s_c t₀,  ‖𝒞_J G‖ ≤ a_c g₁ + s_c g₀,

where:
- a_c = Σ_{j=1}^{8} ‖ū_j‖_∞ and s_c = Σ_{j=1}^{8} ‖∇ū_j‖_∞. The block-banded ℓ² norm is at most the sum of the block norms.
- g₀ = ‖G‖_{Y_c→L²} and g₁ = ‖∇G‖_{Y_c→L²}.

The full inverse follows from the standard 2×2 formula, with ‖𝒮⁻¹‖ ≤ t₀/(1−θ) and correction terms 𝒜⁻¹E(…)Eᵀ𝒜⁻¹. **For invertibility, only G is needed.** For the NK constant ‖DF⁻¹‖, the full ‖𝒜⁻¹‖ and the strips 𝒜⁻¹E and Eᵀ𝒜⁻¹ are also needed, and those come from the finite certificate. This dependence cannot be removed: no corner-only argument certifies that 𝒜 is invertible.

**Why L² and not sup.** If the corner is measured in the certificate's sup-weighted norms, ℬ_J must be evaluated pointwise. That needs ∇ζ of the tail pointwise, which means an H^{3+} tail lemma that we do not have. It also costs the up-embedding β of §4, which is about 1e8 to 1e10. **Decision: the loop is closed in L²/H¹, and sup norms appear only in remainder terms that are multiplied by rounding-size defects.**

## 4. Corner certification from the LU, and the explicit embeddings

**The LU-derived quantity (PROVED, exact algebra).** Order the finite unknowns with J last and factor the computed system as L̃Ũ = 𝒜̃ + ΔA. Higham's bound gives |ΔA| ≤ γ_n |L̃||Ũ|. Then, exactly,

  Eᵀ(L̃Ũ)⁻¹E = Ũ_JJ⁻¹ L̃_JJ⁻¹ = S̃_J⁻¹,

because (U⁻¹)_{J,K} ≠ 0 only for K ≥ J, and (L⁻¹)_{K,J} ≠ 0 only for K ≥ J. Here S̃_J = L̃_JJ Ũ_JJ is the **trailing Schur complement** that the factorisation produces, a dense matrix of size n_J = 8·n_s. The same argument gives:
- (L⁻¹)_{:,J} = E L̃_JJ⁻¹, so the column strip is (L̃Ũ)⁻¹E = Ũ⁻¹E L̃_JJ⁻¹ (n_J back-solves);
- Eᵀ(L̃Ũ)⁻¹ = Ũ_JJ⁻¹(L̃⁻¹)_{J,:} (n_J transposed solves).

**The corner bound.** Write R = (L̃Ũ)⁻¹. Then 𝒜̃⁻¹ = R + R ΔA 𝒜̃⁻¹, so

  G = S̃_J⁻¹ + (EᵀR) ΔA (𝒜̃⁻¹ E),

  ‖G‖_{Y_c→X_c} ≤ ‖S̃_J⁻¹‖_{Y_c→X_c} + ι↓ · β · ‖ΔA‖_fin · ‖𝒜̃⁻¹‖²_fin / (1 − ‖𝒜̃⁻¹‖_fin ‖ΔA‖_fin).

Here ‖·‖_fin is the certificate's weighted-sup norm, and ‖ΔA‖_fin ≤ γ_n ‖ D_Y |L̃||Ũ| D_X⁻¹ ‖_∞ can be computed in O(nnz). The first term is **one dense certified inverse norm**, obtained with the d5fast pattern (approximate inverse, then an interval defect). It is taken in the weighted 2-norm ‖M_X^{1/2} S̃_J⁻¹ K^{1/2}‖₂, where:
- M_X is the Gram matrix of (v, ∇v) on the span;
- K is the Gram matrix of ∇^⊥φ_i, so that ‖r‖_{Y_c} = (r* K⁻¹ r)^{1/2} is exact for weak (Galerkin) rows r_i = ⟨g, ∇^⊥φ_i⟩.

The rigorous bound ‖X‖₂ ≤ √(‖X‖₁‖X‖_∞) is used. The second term is O(u) × β × ‖𝒜⁻¹‖², which is negligible whenever the global finite certificate exists.

**Explicit embeddings** on the spectral span V_N (Chebyshev degree < N in ξ = ln r ∈ [0, ln R], Fourier |m| ≤ M, weight W = 1 + r):
- **Down (sup → L²), valid for any g:**
  ‖g‖_{L²(D_R)} ≤ σ_b ‖W^b g‖_∞, with σ_b² = 2π∫₁^R (1+r)^{−2b} r dr ≤ 2π·2^{2−2b}/(2b−2).
  So ι↓ ≤ σ_b. For b = 4, σ_4 ≤ 0.128. For vorticity, ‖∇v‖_{L²(Ω_ext)} = ‖ω‖_{L²} holds exactly for div-free v ∈ H¹₀.
- **Up (L² → sup), on V_N:**
  dA = e^{2ξ} dξ dθ ≥ dξ dθ. The reproducing kernel on [0, L] × S¹ is at most N²/L · (2M+1)/(2π), using |P_n| ≤ 1 and Σ(2n+1) = N². Hence
  ‖W^b g‖_∞ ≤ β ‖g‖_{L²}, with β = (1+R)^b · N · √((2M+1)/(2π ln R)).
  With R = 100, N = 40, M = 39 and b = 4: β ≈ 6.9e9. This size is why β must only multiply rounding defects.
- The corner functions must be extended to r > R by their exterior (Oseen-DtN) solution, so that 𝒞_J x makes sense on Ω_ext. The norm of that extension is MISSING. It should follow from the exterior energy identity: the Γ-terms ½∮|ω|² cos θ cancel between the interior and exterior pieces, which I checked by hand for the scalar model.

**Requirement R1.** The corner rows must be weak (Galerkin-tested). With collocation rows, Y_c is not a norm on the row data unless there is an H² → sup tail estimate, and that estimate is MISSING.

## 5. How big is θ? (ESTIMATED; formulas evaluated in seconds)

Inputs are those of FF_CONSTANTS: Ω = 0.38249, ν = 0.04, a = 1.18, G_s = 2.84, s = 3.175, giving Y₀ = 13.118. These are grid maxima of the Re_c mean flow, not sup_t, so they are **not verified**. Coupling constants: s_c ≈ 1.42 (from |ω̄₁| ≈ 1.25 plus a geometric sum of the higher harmonics), and a_c ∈ [0.2, 0.45] (A₁(25) = 0.185; the value near the body is unknown). ε is optimised. The corner is **assumed** to scale like the tail (g_i ≈ t_i). That is an assumption, not a bound.

| k₀ | t₀ | t₁ | ‖ℬ𝒟⁻¹‖ (a_c = 0.2 / 0.45) | θ (a_c = 0.2 / 0.45) |
|---|---|---|---|---|
| 36 | 85 | 718 | 264 / 444 | 7e4 / 2e5 |
| 45 | 2.54 | 22.9 | 8.2 / 13.9 | 67 / 193 |
| 60 | 0.545 | 5.89 | 1.95 / 3.42 | 3.8 / 11.7 |
| 80 | 0.213 | 2.92 | 0.89 / 1.62 | 0.79 / 2.6 |
| 100 | 0.122 | 2.02 | 0.58 / 1.08 | 0.33 / 1.17 |
| 140 | 0.061 | 1.33 | 0.35 / 0.69 | 0.13 / 0.47 |

**Verdict (ESTIMATED).** With order-1 coupling, the Lemma-1 tail does **not** close at k₀ ≈ 35. Solvability starts at k₀ ≈ 35, because k₀Ω − Y₀ = 0.27 there, but the loop gain θ is about 1e5. On these estimates, closure needs **k₀ ≈ 100–140**, which is 3–4 times the finite block of Round 7. The loss sits in t₁ ∝ √(t₀/ν), the H¹ tail bound: t₁ ≈ 23 at k₀ = 45, whereas the model 1/√(kΩν) gives about 1.2. A sharp tail bound, of order 1/(kΩ) and 1/√(kΩν), would close at k₀ ≈ 40–45 with θ ≈ 0.4.

## 6. Levers (mathematics, not tested)

1. **Sharpen t₁ (the dominant lever).** The energy bound (i) spends G_s/ν = 71. A weighted or localised energy estimate would help, because stretching is large only in the boundary layer, where the ∂_t-pairing controls v. Round 7 showed that time-averaging and λ^{|k|} weights do not help. A spatial localisation of G_s has not been tried.
2. **Keep the loop as an operator, not a product of norms.** Bound ℬ_J𝒟⁻¹𝒞_J directly on corner functions. Its leading part is ū₋ⱼ·∇ (ikΩ)⁻¹ ūⱼ·∇, and the 1/(kΩ) factor survives if ∇ is controlled on the corner by g₁.
3. **Enlarge k₀ and accept the cost.** The finite certificate is still one sparse LU plus the dense corner S̃_J with n_J = 8·n_s. The size of the corner does not depend on k₀.

## 7. MORNING_RUNS

None proposed. Evaluating ‖S̃_J⁻¹‖ is small, but it requires the spectral orbit, which does not exist (it was REJECTED), and a global finite certificate, whose absence is the coupled-cert REJECTED diagnosis. It would close no gap, and θ fails on estimates anyway at k₀ ≈ 35.

## 8. Status summary

- **PROVED:**
  - band structure and decoupling of the half-ladders;
  - the time-dependent tail lemma on Ω_ext (constants taken as sup_t), including the graph-norm bound;
  - surjectivity of 𝒟 by the method of continuity;
  - the closure criterion θ < 1 with only the corner G;
  - G = S̃_J⁻¹ + remainder, with an explicit remainder bound;
  - explicit embeddings σ_b and β.
- **GIVEN / MISSING:**
  - sup_t constants a, s, G_s, a_c, s_c of the actual orbit;
  - the norm of the exterior extension of the corner functions;
  - Galerkin corner rows (R1);
  - the global finite certificate ‖𝒜⁻¹‖ (the coupled-cert problem is unchanged).
- **ESTIMATED:** θ(k₀) in the table of §5; closure at k₀ ≈ 100–140, not 35.
