# MID_COER_SCHUR — off-diagonal blocks V_Λ ↔ W, coupling across k₀, and the nested Schur condition (item mid-coer-schur, prefix mid_coers_)

This item is pure mathematics. The only computation was a closed-form evaluation of the formulas in §5 (mid_coers_numbers.py, under 1 s). No MORNING_RUNS entry is proposed.
It answers MID_COERCIVE §6 (c) and referee caveat 2 of mid-coercive.

## 0. Setting (as in MID_COERCIVE / MID_L1H)
- 𝒟 = −𝓛 = ∂_t + νA + B, where Bv = P[(U·∇)v + (v·∇)U] and U = U₀ + Ũ (Ũ holds the time harmonics l ≠ 0 of Ū).
- The space is H = time-periodic, divergence-free, H¹₀ at the wall. Its norm is ‖∇v‖ = ‖ζ‖ (space–time L²), and the data live in H′.
- The a-inner product is a(v,w) = ⟨∇v,∇w⟩.
- Splitting:
  - V = V_Λ ⊗ {|k| < k₀}. V_Λ is the finite pencil / low-θ block. **Hypothesis (V):** the basis functions are clamped and supported in r ≤ R, as for V_cheb in MID_COERCIVE §3.
  - W = the a-orthogonal complement of V inside {|k| < k₀}.
  - Q = all of space ⊗ {|k| ≥ k₀}.
  - T = W ⊕ Q is the tail.
  - H = V ⊕ T is a-orthogonal, and W ⊥ Q in both L² and a (the Q split is in time only).
- **Hypothesis (H_W)** (Lemma C′ of MID_COERCIVE, or X2 of mid_coerx for k ≠ 0): for all w ∈ W, ν‖∇w‖² + Re∫∫ w·S w ≥ μ‖∇w‖².
  - For k = 0 on the uncut exterior this is still OPEN (mid_coerx). Everything below is conditional on (H_W).
- Constants:
  - a, G, G_s are as in MID_LEMMA1.
  - ã := sup_{t,x}|Ũ|.
  - Σ(x) := sup_t |∇Ũ(t,x)| and G̃ := sup Σ.
  - κ_W := sup_{w∈W} ∫∫ Σ|w|² / ‖∇w‖².
- ρ := r(1 + ln r).

## 1. Structural facts [PROVED]
- (F1) **νA has no off-diagonal blocks.** For any a-orthogonal pair of subspaces, ⟨νAv, w⟩ = ν a(v,w) = 0.
- (F2) **B₀ (the U₀ part) and ∂_t never couple low and high harmonics.** Both preserve the time harmonic.
  - Coupling across k₀ therefore goes through Ũ only.
- (F3) **∂_t DOES couple V and W.** The coupling is ikΩ⟨v_k, w_k⟩_{L²}, and a-orthogonality is not L²-orthogonality for the radial pencil.
  - This term is missing from MID_COERCIVE. It is included below.
- (F4) **Exterior Hardy inequality with constant 2.** For every t ∈ H¹₀(D): ‖t/ρ‖ ≤ 2‖∇t‖.
  - Proof: in ξ = ln r, ∫|t|²/(r²(1+ln r)²) dx = ∫∫|t|²/(1+ξ)² dξ dθ ≤ 4∫∫|∂_ξ t|² dξ dθ ≤ 4‖∇t‖². This is the 1-D Hardy inequality on s = 1+ξ ≥ 1 with t(s=1) = 0. ∎
- (F5) **Divergence forms (2-D, divergence-free).**
  - (U·∇)v = div(v⊗U).
  - For divergence-free test functions the gradient part of 2 sym(v⊗U) drops, and ‖2 sym(v⊗U) − (v·U)I‖_F = √2 |v||U|.
  - Hence ‖Bv‖_{H′} ≤ √2‖Uv‖_{L²}.
  - For v = ∇^⊥ψ with ψ of compact support: ‖∂_t v‖_{H′} ≤ ‖∂_tψ‖_{L²}, since ⟨∇^⊥φ, t⟩ = ±∫φ curl t and ‖curl t‖ = ‖∇t‖.
- (F6) **Two coupling identities for Ũ** (div Ũ = 0, Ũ = 0 at the wall):
  - ⟨B̃y, z⟩ = −∫ y·(Ũ·∇)z − ∫ Ũ·(y·∇)z.
  - Consequently |⟨B̃y, z⟩| ≤ 2ã‖y‖_{L²}‖∇z‖, and |⟨B̃y, z⟩| ≤ 4 sup(ρ|Ũ|)‖∇y‖‖∇z‖ by (F4).

## 2. Plain Schur across k₀ FAILS (negative result) [PROVED bound; failure INDICATIVE]
- Use L_QQ⁻¹ from MID_L1H (H′→L² constant C_s, H′→H¹ constant K_∇) and (F6).
- The W–Q Schur perturbation satisfies θ_Q := ‖L_WQ L_QQ⁻¹ L_QW‖_{W→W′} ≤ min(8 ã ã_ρ C_s, 16 ã_ρ² K_∇), where ã_ρ := sup ρ|Ũ|.
- It must be < μ ≈ ν/2 = 0.02.
- Indicative: 8C_s ≈ 476 (k₀=36), 55 (k₀=50), 16 (k₀=100), 2.5 (k₀=1000), each multiplied by ã ã_ρ = O(0.1–1).
- **This fails by 3–4 orders of magnitude.**
- Reason: μ ~ ν is tiny, and the plain Schur step pays 1/μ against a Q-inverse of size O(1–50).
- Do not use this route.

## 3. THEOREM J (joint tail inf-sup; replaces the inner Schur level) [PROVED, conditional on (H_W) and existence per MID_LEMMA1 T1–T3]
Let 𝓗 be the time Hilbert transform (𝓗e^{ikΩt} = −i sgn(k)e^{ikΩt}, sign chosen so that Re⟨∂_t q, 𝓗q⟩ = ‖|∂_t|^{1/2}q‖² ≥ k₀Ω‖q‖²).
For v = w + q ∈ T, test with v′ = v + λ𝓗q (λ > 0). Write X = ‖∇w‖, Y = ‖∇q‖, Z = ‖q‖_{L²}, and e := √(κ_W G̃).

**(3.1)** Φ := Re⟨𝒟v, v′⟩ ≥ μX² + νY² + m_λZ² − λa YZ − c_λ XZ,
with m_λ = λ(k₀Ω − G) − G_s and c_λ = 2e + λ(ã + e).

*Proof.*
- Re⟨𝒟v, v⟩ = ν(X² + Y²) + Re∫∫ v·Sv. The time-orthogonality of w and q kills the S₀ cross term.
  - (H_W) handles the w–w term.
  - ∫∫ q·Sq ≥ −G_s Z².
  - For the cross term, |2∫∫ w·S̃q| ≤ 2(∫∫Σ|w|²)^{1/2}(∫∫Σ|q|²)^{1/2} ≤ 2eXZ, using |S̃| ≤ |∇Ũ| ≤ Σ.
- Re⟨𝒟v, 𝓗q⟩:
  - the ∂_t part gives ≥ k₀ΩZ² (the ∂_t w part is time-orthogonal to 𝓗q);
  - the νA part gives Re a(q, 𝓗q) = 0 (𝓗 is skew and commutes with A);
  - |⟨Bq, 𝓗q⟩| ≤ aZY + GZ², as in MID_L1H;
  - ⟨Bw, 𝓗q⟩ = ⟨B̃w, 𝓗q⟩ by (F2). Of this, |∫𝓗q·(Ũ·∇)w| ≤ ãZX and |∫∫𝓗q·(∇Ũ)w| ≤ eXZ, by Cauchy–Schwarz with weight Σ, using ‖𝓗q‖ = Z. ∎

**(3.2) Threshold.** Φ > 0 for some λ if and only if the 3×3 form is positive definite, i.e. m_λ > c_λ²/(4μ) + λ²a²/(4ν). Optimising in λ gives:

  **k₀Ω > Y₀^T := G + e(ã + e)/μ + 2√( (G_s + e²/μ) · ((ã + e)²/(4μ) + a²/(4ν)) ),**  with λ* = √((G_s + e²/μ)/P).

- Check: when ã = e = 0 this gives Y₀^T = G + a√(G_s/ν) = Y₀ of MID_LEMMA1. It is consistent.

**(3.3) Tail inverse bound.**
- Pick c_*, c_Z > 0 such that M(λ) − diag(c_*, c_*, c_Z) ⪰ 0, i.e.
  m_λ − c_Z ≥ c_λ²/(4(μ − c_*)) + λ²a²/(4(ν − c_*)).
- Since ‖∇v′‖² = X² + (1+λ²)Y² (because Re a(q, 𝓗q) = 0 and 𝓗 is an isometry), the tail T-compression 𝒟_T = P_T𝒟P_T satisfies:
  - ‖𝒟_T⁻¹‖_{T′→T} ≤ τ_T := √(1+λ²)/c_*.
  - ‖q‖_{L²} ≤ τ_Q^{L²}‖f‖, with τ_Q^{L²} := √(1+λ²)/(2√(c_* c_Z)).
  - ‖Σ̃^{1/2}w‖ ≤ √(νε_W) τ_T‖f‖ for any radial weight Σ̃ with ∫Σ̃|w|² ≤ νε_W‖∇w‖² on W. From Lemma C′, ε_W = max(β/(n₀²−4), 1/Λ).
- Existence (Banach–Nečas–Babuška): the adjoint 𝒟* = −∂_t + νA + B* satisfies the same inf-sup with the same constants, using test v − λ𝓗q; each estimate above is symmetric under (F6).
  - Galerkin in (harmonics × space) with uniform inf-sup, then a limit.
  - On the exterior this inherits MID_LEMMA1 T1–T3 [PLAUSIBLE → see MID_DTN_TRANSFER] and the k = 0 part of (H_W) [OPEN].
- **Answer to the item.** "‖D⁻¹‖ ≤ 1/μ on P_W L P_W" extends to the actual tail W ⊕ Q as τ_T = √(1+λ²)/c_*, with c_* < μ, **provided k₀Ω > Y₀^T**. There is no Schur loss.

## 4. Off-diagonal blocks V ↔ T and the outer Schur condition [PROVED bounds; the condition is a finite check]
For v ∈ V (compact support by (V)) and t = w + q ∈ T, define:
- F(v) = ∂_t v + (U·∇)v + (v·∇)U;
- F*(v) = ∂_t v + (U·∇)v − (∇U)ᵀv.

Then:
- ⟨𝒟v, t⟩ = ⟨F(v), t⟩;
- ⟨𝒟t, v⟩ = −⟨t, F*(v)⟩ (periodic IBP in t, skewness of U·∇, compact support);
- a(v,t) = 0 by (F1).

**Block bounds (each constant is a sup over the finite space V, i.e. a generalized eigenvalue of a Gram matrix against the a-Gram matrix):**
- (4.1) ‖D_TV‖_{V→T′} ≤ γ_TV := sup_v √( νε_W‖Σ̃^{-1/2}F(v)‖² + 2‖Ũv‖² ) / ‖∇v‖.
  - W part: weighted Cauchy–Schwarz.
  - Q part: only Ũ reaches Q (F2). The divergence form (F5) gives √2‖Ũv‖.
  - Coarser alternative for the W part: ‖∂_tψ_v‖ + √2‖Uv‖ (F5), or 2‖ρF(v)‖ (F4).
- (4.2) ‖D_VT D_TT⁻¹‖_{T′→V′} ≤ η_VT := sup_v [ √(νε_W) τ_T ‖Σ̃^{-1/2}F*(v)‖ + τ_Q^{L²} ‖P_{≥k₀}F*(v)‖ ] / ‖∇v‖.
- (4.3) **Outer Schur condition.** Let δ_V := ‖M_VV⁻¹‖₂, where M_ij = ⟨𝒟e_j, e_i⟩ in an a-orthonormal basis of V. If

  **q := δ_V · η_VT · γ_TV < 1**

  (or, sharper, ‖M_VV⁻¹ C‖ < 1 with ‖C‖ ≤ η_VT γ_TV), then 𝒟 : H → H′ is invertible.
  - With s = δ_V/(1−q): ‖𝒟⁻¹‖_{H′→H} ≤ ‖[[s, sη_VT],[τ_Tγ_TV s, τ_T + τ_Tγ_TV s η_VT]]‖₂.
  - The block norms combine in the ℓ² way because V ⊥_a T, and the dual norm splits Pythagoreanly (Riesz).
- Scaling [INDICATIVE]: with τ_T ≈ 1/μ ≈ 2/ν, q ≈ 2δ_V ε_W Φ_VΦ*_V, where Φ_V = sup‖Σ̃^{-1/2}F(v)‖/‖∇v‖. **q < 1 needs ε_W small**, i.e. Λ and n₀ above the "μ = ν/2" values of MID_COERCIVE §4, so dim V grows.
  - Because of the Floquet phase mode, δ_V may be large unless the phase condition is in M_VV.
  - This is the main open risk of the outer level. Whether q < 1 holds is UNKNOWN until V_Λ, x̄ and Σ̃ exist.

## 5. Numbers (all INDICATIVE: MID_LEMMA1_v2 table values a=1.18, G=3.2, G_s=2.83, ν=0.04, Ω=0.3825; μ = ν/2; κ_W ≤ ν−μ; ã, G̃ are GUESSES)
| ã | G̃ | Y₀^T | k₀ > | √(1+λ*²) |
|---|---|---|---|---|
| 0.2 | 0.5 | 16.1 | 42 | 1.16 |
| 0.2 | 1.5 | 19.9 | 52 | 1.19 |
| 0.4 | 0.5 | 18.3 | 48 | 1.13 |
| 0.4 | 1.5 | 23.1 | 61 | 1.16 |

- The baseline Y₀ is 13.1 (k₀ ≥ 35).
- Crossing k₀ jointly costs roughly ×1.2–1.8 in k₀. The plain Schur route (§2) is hopeless.

## 6. Status
- **PROVED:** F1–F6 (including the Hardy constant 2 and the √2 divergence form); the §2 bound and its failure mechanism; Theorem J (3.1)–(3.3) with the explicit threshold Y₀^T, which reduces to Y₀; the §4 block bounds and the outer Schur criterion with the explicit ‖𝒟⁻¹‖ formula.
- **CONDITIONAL:** (H_W) at k = 0 on the uncut exterior [OPEN, mid_coerx]; exterior existence [PLAUSIBLE, T1–T3]; hypothesis (V) (compact support of V).
- **NEW correction:** ∂_t couples V and W (F3). MID_COERCIVE's block picture omitted it.
- **INPUTS needed (not computed):** ã, G̃, Σ, κ_W (build the pencil with weight ≥ Σ, so that κ_W ≤ ν − μ); ε_W, δ_V, Φ_V, Φ*_V (finite Gram eigenproblems on V once V_Λ and x̄ exist).
- No MORNING_RUNS entry: no small run is certain to close a gap, because the inputs require the spectral orbit, which does not yet exist.
