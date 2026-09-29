# 12 — NORM-a₁: block-consistent k ≠ 0 norms (velocity form, all k, on r > R₁)

2026-09-27. Parameters: Re = 65, ν = 2/65, a = 1/(2ν) = 16.25, R₁ = 100, Ω ∈ [0.45, 0.52], W(x)² = (1+|x|)(1+s(x)), s = |x| − x₁ (UNCAPPED W, as in 07/08 and ASM §12).
Architecture: Option E (F on the whole exterior; DtN only inside A). Nothing here needs x̄.
Script (new): `scripts/norma1_kernels.py` (float only; parts `check` 2 s, `maj` 13 s, `mu` 3 s, `ek` 5 s, `mubound` 20 s). No other file was edited.

## 0. Verdict

| item | status |
|---|---|
| New norm pair (§2): X_ext = Σρ^{|k|}(1+|k|) sup W\|v_k\|, Y_ext = flux part sup W²\|G_k\| ⊕ "Ω-class" part sup W\|m_k\| (f_k = ∇·G_k + ik m_k, div m_k = 0) | DEFINED; k = 0 row is exactly 07 |
| Circulation (potential-vortex, r⁻¹) mode at k ≠ 0 admissible in X | PROVED (§2.3) |
| (b) All quadratic monomials X×X → Y, coefficient 1 each; exterior Lip(DF) ≤ 3 | PROVED (§3, Lemma Q′) |
| Single-valued pressure / circulation bookkeeping; a zero of F has Γ_k(∞) = 0 | PROVED (§4, Lemma SV) |
| (a) Whole-plane Oseen-about-e₁ at λ = ikΩ̄: bijective Y_ext → X_ext, bounded inverse | PROVED in structure (§5–§6); constants INDICATIVE: flux part ≤ 13.40·266.5 + 249 ≈ 3.82e3 (k-uniform), Ω-class part μ̄_k ≤ 1.85e3 (max at k = 1, Ω = 0.45) |
| 09 Obstruction B under the new pair | DISSOLVED (§6.3): the offending data are not in Y_ext, and every datum F produces is |
| (c) Compatibility with 07 (k = 0), ℓ¹_ρ, interior R-b | PROVED at the level of weights (§7); transmission trace constants to recompute |
| x̄-coupling (v̄⊗v + v⊗v̄) | BOUNDED, coefficient 2‖v̄‖_X; NOT small (the C3 issue now at every k) → must sit inside A |
| Exterior-domain version (overlap, as 08) at k ≠ 0 | STRUCTURE carries over; constants MISSING (new sub-leaf EXT-BDRY-k, x̄-free) |

**NORM-a₁: RESOLVED as a design question (no longer blocking).** What remains are constants (certification of c_M, c₀_M, μ̄_k in arb; EXT-BDRY-k) and the re-checks of §8.

---

## 1. Diagnosis (why a₁ failed, in one paragraph)

09 §1.3: vorticity-row data g ~ r^{-7/4} generate circulation Γ(ρ) = (1/λ)∫_{r<ρ} g ~ ρ^{1/4}, while a₁ demands |u| ≲ r^{-1-σ}, i.e. Γ(ρ) → 0. Two things are wrong at once: (i) the **data class** (a pointwise vorticity datum is the curl of a momentum forcing with non-integrable circulation), and (ii) the **solution weight** (a₁ forbids the r⁻¹ potential-vortex tail, which *is* the correct response to the one non-divergence momentum forcing that F actually produces, the Ω∂_s term). Under Option E the exterior rows can be posed in momentum form, so both can be fixed there, while the interior (r ≤ R₁, a bounded region where Obstruction B cannot occur because it needs R → ∞) keeps R-b.

## 2. The norms

### 2.1 Interior (1 ≤ r ≤ R₁): unchanged
R-b seminorms a₀, a₁, b, d, e of ASM_NORM_RB §1 / ASM §12, restricted to r ≤ R₁. On a bounded set every polynomial weight is equivalent to 1, so V is no longer structurally needed; σ may be kept (to leave 06/10 untouched) or set to 0 (removes the (1+R)^σ = 3.17 penalty; forces re-check of 06). **Recommendation: keep σ = 1/4 for now** (zero re-work), revisit when ‖A‖ is budgeted.

### 2.2 Exterior (r > R₁), all k (velocity u = e₁ + v, v = Σ v_k e^{iks})
- **X_ext:** ‖v‖_X := Σ_k ρ^{|k|}(1+|k|)·N(v_k), N(v_k) := sup_{r>R₁} W|v_k|.
  - k = 0 term = 07's N(v). The (1+|k|) factor is the ASM §8.3 Wiener weight; it is the "|k|-weighted velocity row" that 09 asked for.
- **Y_ext:** ‖f‖_Y := Σ_k ρ^{|k|}(1+|k|)·n(f_k), with
  n(f_k) := inf{ sup W²|G_k| + sup W|m_k| : f_k = ∇·G_k + ik m_k modulo ∇(single-valued p), div m_k = 0 },  m₀ ≡ 0.
  - **Flux part** G_k: momentum flux (07's class at k = 0).
  - **Ω-class part** ik m_k: a divergence-free, W⁻¹-bounded field times ik. It exists only to carry the Ω∂_s monomial and the Ω-column (§3). It may carry circulation.
- **Rows modulo single-valued gradients only.** The exterior {r > R₁} is not simply connected; ∇θ is curl-free but not a single-valued gradient. It lies in the Ω-class (m = ∇θ/(ik)), and the quotient must NOT remove it. In weak form: test against C^∞_{c,σ}({r > R₁}), which contains the "ring" fields ∇^⊥χ with χ = 1 near r = R₁, 0 far out; these detect ∇θ.
- **Recommended row form:** the solved (integral) form F_ext(x) = v − 𝒮[nonlinear + coupling + data], with 𝒮 the overlap solution operator of 08 generalised to λ = ikΩ̄ (§6.2). Then F_ext is exactly quadratic, maps into X directly, and no graph norm is needed. The strong form with a graph norm (ASM §8.2) also works; nothing below depends on the choice.

### 2.3 The circulation mode is admissible [PROVED]
Take v = γ e^{iks}∇^⊥log r (|v| = |γ|/r). W|v| = |γ|√((1+r)(1+r−x₁))/r ≤ |γ|√((1+r)(1+2r))/r ≤ √2|γ|(1+1/R₁) ≈ 1.43|γ| on r > R₁. So N(v) < ∞ with no log and no σ. By Fix(S), ω_k(x₁,−x₂) = (−1)^{k+1}ω_k, so this mode lives at odd k (even-in-x₂ vorticity), m = ±1 in the Cartesian components. It is exactly the mode R-b's a₁ excluded.
(Flag, not mine to fix: ASM_THEOREM §2.1's parity sentence says "odd k: ω_k odd in x₂; even k incl. 0: even". Under S: ω ↦ −ω∘S⁻¹ this is reversed; 09 §1.3 has it right. It matters here only for *where* circulation can occur, odd k.)

## 3. Lemma Q′: every quadratic monomial, explicit coefficients [PROVED]

**Tools.** (W1) Submultiplicativity W(x) ≤ W(y)W(x−y): 1+|x| ≤ (1+|y|)(1+|x−y|) and s(x) ≤ s(y)+s(x−y) (07 T1), so 1+s(x) ≤ (1+s(y))(1+s(x−y)). (W2) Wiener: ρ^{|k|} ≤ ρ^{|j|}ρ^{|k−j|} and (1+|k|) ≤ (1+|j|)(1+|k−j|).

The exterior NS rows (momentum, Option E) are, at harmonic k:
 ikΩ v_k + ∂₁v_k − νΔv_k + ∇p_k = −∇·Σ_j v_j⊗v_{k−j} + (data).
Split Ω = Ω̄ + h_Ω; ikΩ̄ v_k goes into the operator 𝓛_k (λ = ikΩ̄), ik h_Ω v_k is the Ω-monomial.

| monomial (row k) | form | bound on its n(·) | pair |
|---|---|---|---|
| v₀⊗v₀ → 0 | flux | W²\|v₀\|\|v₀′\| ≤ N(v₀)N(v₀′) | 07 Lemma Q |
| v_j⊗v_{−j} → 0 (Reynolds stress, j ≠ 0) | flux | ≤ N(v_j)N(v′_{−j}) | new: exact weight match (07 §4(4)'s "decays faster" no longer needed) |
| v₀⊗v_k + v_k⊗v₀ → k (k=0 × k≠0) | flux | ≤ N(v₀)N(v′_k) + N(v_k)N(v′₀) | new |
| v_j⊗v_l → k, j,l,k ≠ 0 | flux | ≤ N(v_j)N(v′_l) | new |
| ik h_Ω v_k (Ω∂_s monomial) | Ω-class, m = h_Ω v_k (div-free) | ≤ \|h_Ω\|N(v_k) | new (replaces R-b's c·d) |
| Ω-column ik v̄_k (fixed) | Ω-class | ≤ N(v̄_k) | – |
| x̄ coupling v̄⊗v + v⊗v̄ (linear) | flux | ≤ 2Σ N(v̄_j)N(v_{k−j}) | bounded, not small |

Summing with (W2): for the bilinear part B(v,v′) = Σ v_j⊗v′_{k−j},
 ‖∇·B(v,v′)‖_Y ≤ ‖v‖_X‖v′‖_X,  ‖ik h_Ω v‖_Y ≤ |h_Ω|‖v‖_X   (coefficient 1 each; (1+|k|) is carried by m exactly, no loss).
Hence on the exterior block **‖DF(x) − DF(y)‖_{X→Y} ≤ 2‖v−v′‖ + |Ω−Ω′| + ‖v−v′‖ ≤ 3‖x−y‖** (sum norm on (v, Ω)). No Hölder part is needed anywhere: every product is a pointwise sup product and no derivative of v enters F's nonlinear part. The pressure never enters (quotient). ∎

## 4. Lemma SV: circulation bookkeeping and single-valued pressure [PROVED]

Let ρ > R₁ and Γ(ρ) := ∮_{r=ρ} v_k·τ. Take the tangential component of the row-k momentum equation on r = ρ and integrate over the circle. ∮∂_τ p = 0 for single-valued p; ∮(∇·G)·τ and ∮(∂₁v − νΔv)·τ → 0 as ρ → ∞ for fields with the X/Y decay and the interior regularity of T2 (∮|∇·G| ≤ 2πρ·sup|∇G| etc.; T2 bootstrap gives |∇^j v| ≲ W⁻¹ on r > R₁ for a solution). Hence

 λΓ_v(∞) = ik Γ_m(∞),  i.e.  Γ_v(∞) = Γ_m(∞)/Ω̄.

Consequences:
1. **A zero of F has Γ_k(∞) = 0 for every k ≠ 0.** At a zero x*, the exterior rows say that v* solves the full NS momentum equation at frequency Ω* (the split Ω* = Ω̄ + h_Ω is only bookkeeping: ikΩ̄v + ik h_Ω v = ikΩ*v), with single-valued p and no data. Applying the identity to the equation at λ* = ikΩ* with m = 0 gives Γ_k(∞) = 0. Then, with the wall identity ν∮_{r=1}∂_rω = ∮∂_τp (u = 0 on the wall), the interior pressure is single-valued too: 2πc_k = −ikΩΓ_k(∞) = 0. So the vorticity-stream interior plus momentum exterior produces a genuine NS solution; this closes the gap that R-b's a₁ (via ASM_NORM_RB §5(ii), circular per 09) was meant to close.
2. **The inverse must produce r⁻¹ tails from Ω-class data**, with amplitude Γ_m(∞)/Ω̄. §2.3 shows X admits them. So allowing them in X is necessary, and harmless for the theorem by item 1.
3. Interior vorticity data (bounded support) produce circulation that is absorbed by the wall flux (the interior ψ–ω rows do not see ∇θ); no exterior tail is forced. Bounded-domain issue only.

## 5. The two kernel lemmas (whole plane, λ = ikΩ̄, k ≠ 0)

### 5.1 Lemma M: the Ω-class inverse [PROVED; constants INDICATIVE → easy to certify]
Let G_λ(z) = (2πν)⁻¹ e^{az₁}K₀(qr), q = √(a² + λ/ν), the scalar fundamental solution of λ + ∂₁ − νΔ. For div m = 0 with sup W|m| < ∞,

 u := ik G_λ ∗ m  solves (λ + ∂₁ − νΔ)u = ik m, div u = 0, with p = 0,

(the convolution converges absolutely: G_λ decays like e^{−κr} in every direction, κ_k = Re q − a > 0). By (W1),

 sup W|u| ≤ μ_k · sup W|m|,  μ_k := |k|∫|G_λ(z)|W(z) dz.

**Majorant (proved):** |K₀(w)| ≤ K₀(Re w) (from K₀(w) = ∫₀^∞ e^{−w cosh t}dt) and K₀(x) ≤ √(π/2x)e^{−x} (DLMF 10.40(ii), ℓ = 1, a₁(0) = −1/8 < 0; as in 07 §7). So |G_λ(z)| ≤ (2πν)⁻¹√(π/(2αr)) e^{−κr − a s(z)}, α = Re q, and μ_k ≤ μ̄_k := |k|× (explicit elementary double integral).

INDICATIVE (float quadrature; `norma1_kernels.py mu`, `mubound`):

| Ω | k=1 | 2 | 3 | 5 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|---|
| 0.45 μ̄_k | 1842 | 470 | 215 | 84.5 | 28.1 | 12.8 | 8.1 |
| 0.52 μ̄_k | 1197 | 307 | 142 | 57.0 | 20.1 | 9.8 | 6.6 |
| κ_k (Ω=0.48) | 0.0071 | 0.028 | 0.063 | 0.17 | – | 2.09 | 5.45 |

The true μ_k (|K₀(qr)| directly) agrees to < 0.3 %. Closed-form check: μ₁ ≈ Γ(3/2)κ₁^{−3/2} = 1487 vs 1519 (Ω = 0.48). For large k, μ̄_k → O(1/Ω) (κ ~ √(kΩ/2ν)), so **sup_k μ̄_k = μ̄₁ ≤ 1.85e3 on Ω ∈ [0.45, 0.52]** (INDICATIVE; monotone in k and Ω on the table).
- Meaning: μ₁ is large because the k = 1 wake mode decays over 1/κ₁ ≈ 140 radii and W ~ √x there: it is the physical Ω-sensitivity of the street, not a proof artefact.
- Certification: one 2-D elementary integral per (k, Ω-endpoint) in arb, plus monotonicity in Ω (μ̄_k is decreasing in α). Script-sized.

### 5.2 Lemma U: the flux inverse with a k-uniform kernel majorant [PROVED in structure; constants INDICATIVE]
**Representation.** With the unsteady-Stokes (heat–Leray) kernel K_ij(z,t) = δ_ijΓ_t − ∂_i∂_jΨ_t, Γ_t = e^{−r²/4νt}/(4πνt), Ψ_t′(r) = (1 − e^{−r²/4νt})/(2πr):

 E_λ(z) = ∫₀^∞ e^{−λt} K(z − te₁, t) dt.

Check: at λ = 0 this reproduces 07's closed-form ∇𝔈 to 1e-9 relative at six points, including r = 1 and the wake axis (`check`).

**Majorant.** For λ ∈ iℝ, |e^{−λt}| = 1, so

 |∇E_λ(z)| ≤ M(z) := ∫₀^∞ |∇K(z − te₁, t)|_F dt  for EVERY k.

M is finite for z ≠ 0: the integrand is bounded as t → 0 (heat part exponentially small, static part ∇³Φ(z)) and O(t⁻³) as t → ∞ (static part at distance ~ t).

INDICATIVE (`maj`; grid r ∈ [1, 1e4] with wake clustering, 24-point Gauss panels):
- c_M := sup_{|z|≥1} W²M = **13.40** (attained at r ≈ 1, θ ≈ 0.16); large-r profile 7.36 (r=10), 6.76 (100), 6.70 (1e3), 6.69 (1e4). For comparison the signed k = 0 kernel has c_E = 8.34 and far profile 4.06: the majorant loses ≤ 1.65×.
- c₀_M := sup_{|z|<1} ν|z|M = **0.2034** (07: c₀ = 0.175; Stokeslet limit 1/2π).

**Bound.** As in 07 §9 (local part with weight ratio ≤ 6, far part via Lemma C, PROVED, C_c ≤ 266.5):

 sup W|∇E_λ ∗ G| ≤ [c_M·266.5 + 6·2πc₀_M/ν]·sup W²|G| ≈ [3571 + 249]·sup W²|G| ≈ **3.82e3·sup W²|G|**, uniformly in k.

Float "true-kernel" value is presumably ≈ 15–20 (07 gave 15.7 at k = 0); like 07 the looseness is Lemma C's factor 24.

**Per-k true constants** (not needed for the proof; they show the tail gains). sup_{1≤|z|≤100} W²|∇E_λ| at Ω = 0.48 (`ek`, coarse grid): k = 1: 7.19, k = 3: 6.47, k = 10: 6.98, k = 30: **0.78**. For k ≳ 17 (kΩ/ν > a²) the near field decays on the scale √(ν/kΩ), so the flux inverse gains roughly like k^{-1/2}. This is the lever for the |k| ≥ k₀ tail (§8, TAIL-EXT).

## 6. Surjectivity with a bounded inverse (item (a))

### 6.1 Whole plane [PROVED, given the constants of §5]
**Theorem N.** For k ≠ 0 and λ = ikΩ̄, the map u ↦ (λ + ∂₁ − νΔ)u + ∇p (div u = 0) is a bijection from {u : N(u) < ∞, equation holds with f ∈ Y_ext} onto Y_ext, with

 N(u_k) ≤ C_flux·sup W²|G_k| + μ_k·sup W|m_k|,  C_flux ≤ 3.82e3, μ_k ≤ 1.85e3,

hence (1+|k|)N(u_k) ≤ max(C_flux, sup μ_k)·(1+|k|)n(f_k), and summing, ‖𝓛⁻¹‖_{Y_ext→X_ext} ≤ max(3.82e3, 1.85e3) (INDICATIVE constants inside a proved formula).
*Existence*: u = −∇E_λ∗G + ik G_λ∗m (both absolutely convergent by Lemma C / §5.1).
*Uniqueness*: if N(u) < ∞ and the homogeneous equation holds, curl gives (λ + ∂₁ − νΔ)ω = 0 with ω tempered; the symbol λ + iξ₁ + ν|ξ|² vanishes nowhere (real part zero only at ξ = 0, where it is λ ≠ 0), so ω = 0; then u is harmonic and bounded, decaying, so u = 0.
*Independence of the representation*: two representations of f give two solutions of the same equation, both in X; uniqueness. So A is well defined on Y_ext without choosing representations. ∎

### 6.2 Exterior {r > R₁} [STRUCTURE PROVED (as 08 Thm 1); constants MISSING]
08's overlap representation needs only (i) a whole-plane fundamental solution, (ii) its pressure kernel, (iii) a cut-off χ on 98 ≤ r ≤ 99. At k ≠ 0: (i) is E_λ with the majorants |E_λ| ≤ ∫₀^∞|K| dt and |∇E_λ| ≤ M (both k-uniform); (ii) the pressure kernel is λ-independent (∇Φ, the Laplace kernel), so 08's pressure part carries over verbatim. The Ω-class data need one extra overlap term: div(χm) = χ′m_r ≠ 0, whose contribution is ik∇H_λ∗(χ′m_r) with H_λ = G_λ∗Φ; since ∮m·n = 0 (div m = 0, zero wall flux) this source has zero mean, so the term decays like r⁻² and is bounded by a constant × sup_{98≤r≤99}W|m|.
New sub-leaf **EXT-BDRY-k** (x̄-free, MISSING): the k ≠ 0 analogues of 08's 25 and 19.5, plus the χ′m_r constant. Same B&B machinery as 08, with M in place of |∇𝔈|.

### 6.3 Re-running 09 Obstruction B on the new pair [PROVED: it no longer obstructs]
- 09's data were vorticity data f_R = χ_R(Ŵ³V)⁻¹. As momentum data they are f = ∇^⊥Δ⁻¹f_R-type fields with ∮_{r=ρ}f·τ = ∫_{r<ρ}f_R ~ ρ^{1/4}. They are not flux data with sup W²|G| < ∞ (a flux has ∮(∇·G)·τ → 0), and in the Ω-class they need Γ_m(ρ) ~ ρ^{1/4}, i.e. sup W|m| = ∞. So **f_R ∉ Y_ext** uniformly in R: the sequence that forced ‖A‖ = ∞ is not a sequence of admissible data.
- Conversely every datum F can produce on the exterior is in Y_ext (Lemma Q′, table in §3), and every element of Y_ext has a preimage in X_ext (Theorem N). The circulation it carries (Ω-class only) comes out as the r⁻¹ tail of §2.3, bounded by Lemma SV: |Γ_u(∞)| = |Γ_m(∞)|/Ω̄.
- The interior is bounded, so 09's R → ∞ argument has no room there.

## 7. Compatibility (item (c))

1. **k = 0 (07).** Identical: the k = 0 term of X_ext/Y_ext is N(v₀) = sup W|v₀|, M(F₀) = sup W²|F₀| (m₀ = 0). 07's Lemma Q, c_E ≤ 8.40, c₀ ≤ 0.20, Lemma C ≤ 266.5 and the 2.49e3 bound are used unchanged. The k ≠ 0 × k ≠ 0 → 0 Reynolds stress lands in 07's Y with coefficient 1 (exact weight match).
2. **ℓ¹_ρ harmonic weighting.** (1+|k|)ρ^{|k|} on both X and Y; Wiener submultiplicativity (ASM §8.3) makes every bilinear coefficient 1. The inverse constants are k-uniform (flux) or sup_k μ̄_k (Ω-class), so the ℓ¹ sum costs nothing extra.
3. **Interior R-b ↔ exterior velocity at r = R₁.** All weights are bounded above and below on r ≤ R₁ + 1, so transmission rows are bounded between the two; the constants are traces: W(100,θ)² ∈ [101, 20301] against Ŵ³V, Ŵ²V at r = 100. To recompute (10 A.2 used R-b weights on the exterior side, see §8).
4. **Far wake / group A / WHC.** On the wake axis W ~ √x, i.e. the same x^{1/2} velocity weight group A uses at k = 0 (07 §4(5)); for k ≠ 0 the far-wake ladder (11) must be stated in, or shown equivalent to, W|v_k| on x > R₀. Re-check item.
5. **Lemma T / T-surj (04, 09 §2).** Norm-free L² statements; unaffected. They now feed only compactly supported data and the tail core.

## 8. What changes in existing leaves (re-check list)

| item (file) | was | now |
|---|---|---|
| ASM_NORM_RB §1 a₁, b, d, §2 Y1 | whole domain | **interior only (r ≤ R₁)**; exterior k ≠ 0 rows use §2.2 |
| ASM_NORM_RB §5(ii) "Γ_j = 0 holds on X; the inverse delivers it" | PROVED (circular, 09) | **WITHDRAWN**; replaced by Lemma SV (§4) |
| ASM_NORM_RB §4 Lip (interior monomials, L_q ≤ 1.527) | PROVED | unchanged on r ≤ R₁; **exterior monomials replaced** by Lemma Q′ (Lip ≤ 3) — re-sum the Lip max formula (L_ext) |
| ASM_NORM_RB §5(ii) cost (1+R)^σ = 3.17 on k≠0 residual at r = R | budgeted | exterior residual now in W², W weights; the factor stays only if σ kept in the interior rows |
| 07 §4(4) cross-harmonic terms "decay faster than W⁻²" | remark | replaced by exact match, coefficient 1 (Lemma Q′) |
| 07 §3–§9 (k = 0) | PROVED / C-R | **unchanged** |
| 08 Thm 1 + constants 25, 19.5 | k = 0 | k ≠ 0 analogue needed: **EXT-BDRY-k MISSING** |
| 09 §1.3 Obstruction B | blocking | **dissolved** (§6.3); 09 §1.3 remains correct for R-b |
| 09 §1.5 G1 | open | CLOSED by this file |
| 09 §1.5 G2 (ℓ¹ with \|k\|, √k Agmon loss) | open | **exterior: closed** (kernel route, k-uniform); interior tail (bounded region, near wall) still open |
| 09 §1.5 G4 (u·∇Ω_U needs sup u) | waiting on G1 | sup W\|u\| is now an X row on the exterior; interior bounded |
| 10 A.2 (C_{k,m} ≤ 1.2e-4 via R-b sup-traces from the exterior side) | PROVED | **RE-CHECK** with exterior traces sup W\|v\| (10 flagged this itself, its item 2) |
| 11 WHC (k ≠ 0 far-wake ladder) | REDUCED | **RE-CHECK** norm equivalence with W\|v_k\| on x > R₀ |
| 06 interior Lip 146.6 | PROVED | unchanged if σ kept; re-check if σ → 0 |
| N2 (residual) / EXT-XBAR | MISSING | residual must be delivered as ∇·G + ik m with certified sup W²\|G\|, sup W\|m\| |
| C3 (07 §5(b)) | k = 0 only | now **at every k**: v̄₀⊗v_k + v_k⊗v̄₀ has coefficient 2N(v̄₀) = O(1); inside A, not Neumann |
| B4 / TAIL-EXT (new) | – | exterior tail |k| ≥ k₀: use §5.2 per-k decay (0.78 at k = 30) to make the x̄ coupling small, or Lemma CT; OPEN, x̄-free in structure |

## 9. Self-referee

- **R1 (the Ω-class is not a loophole).** Is putting ik m in Y "cheating", i.e. could any datum be written as ik m? No: m must be div-free with sup W|m| < ∞, and the inverse is bounded on exactly that class (Lemma M). The 09 data fail the membership test (§6.3). ✓
- **R2 (div m = 0 for the Ω-monomial).** m = h_Ω v_k with v_k div-free ✓. In the exterior with the cut-off, div(χv) = χ′v_r, handled in §6.2 (zero-mean source). ✓
- **R3 (majorant step).** |∫e^{−λt}∇K dt|_F ≤ ∫|∇K|_F dt needs absolute convergence: integrand bounded near t = 0 for z ≠ 0 and O(t⁻³) at ∞. ✓ Then |u| ≤ ∫M(x−y)|G(y)|_F dy by Cauchy–Schwarz on the contracted indices, as in 07. ✓
- **R4 (the representation of E_λ).** Laplace transform in t of the Oseen (moving-frame unsteady Stokes) semigroup; sign of the drift checked by the λ = 0 match to 07 (1e-9). ✓
- **R5 (uniqueness).** Uses only tempered-distribution Fourier analysis and bounded harmonic ⇒ constant; λ ≠ 0 is essential (at k = 0 07 handles it). ✓
- **R6 (Lemma SV item 1).** Uses T2 regularity of a solution (decay of ∇v, ∇²v) to kill the circle integrals — fine for the zero of F; not claimed for arbitrary X elements. ✓ The wall identity ν∂_nω = ∂_τp (with orientation) is the standard no-slip consequence. ✓
- **R7 (honest limits).** (i) c_M, c₀_M, μ̄_k are float (grid sup / quadrature), not certified; the grid for c_M is 41 radii × ≈ 70 angles; the sup sits at r ≈ 1 where the grid is dense in θ but I did not refine in r below the first radius. (ii) 3.82e3 is a proved formula with INDICATIVE inputs and is ~200× loose (Lemma C). (iii) The x̄ coupling is bounded, not small; the k ≠ 0 exterior inverse about x̄ is a Z₀ question. (iv) EXT-BDRY-k constants not computed. (v) μ₁ ≈ 1.2e3–1.8e3 enters ‖A‖ on the Ω-class component; it multiplies Z₂, where it is harmless at r ~ 1e-7, but it must be budgeted.
- **R8 (did I break the k = 0 route?).** No: the k = 0 slot is byte-identical to 07, including the absence of m₀. ✓
- **R9 (parity flag).** ASM §2.1's parity sentence is inconsistent with its own S; flagged in §2.3, not edited.

## 10. Ledger updates proposed (for 02; not edited here)
| leaf | new status |
|---|---|
| NORM-a₁ | RESOLVED (design + structural proofs, 12); constants INDICATIVE: C_flux ≈ 3.82e3 (k-uniform), sup μ_k ≈ 1.85e3; certification in arb is script-sized |
| EXT-BDRY-k | NEW, MISSING, x̄-free: k ≠ 0 overlap constants (08 analogue) |
| TAIL-EXT | NEW, OPEN, x̄-free in structure: exterior |k| ≥ k₀ via per-k kernel decay |
| ASM_NORM_RB §5(ii) | WITHDRAWN → Lemma SV (12 §4) |
| 10 A.2, 11 WHC norm match | RE-CHECK under 12 §2.2 |
| C3 | extended to all k |
