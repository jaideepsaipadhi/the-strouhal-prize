# ASM_G1 — a rigorous, evaluable bound for G₁ = sup_{r≥R}|∇v̄₁| / A₁(R), and the A₁ convention (R6)

asm-g1, round 1. Pure mathematics; the only computation was a 1-second closed-form evaluation. No MORNING_RUNS entry.

## 0. Convention (closes R6)

- Fourier convention: x̄(t) = Σ_k x̂_k e^{ikΩt}, with x̂_{−k} = conj(x̂_k). **v̄₁ := v̂₁(x) ∈ ℂ²**, the complex coefficient.
- **A₁(R) := sup_{r≥R} |v̂₁(x)|**, where |·| is the Hermitian norm on ℂ². This is the "0.185" convention.
- The real oscillation amplitude is sup_t|v̂₁e^{iΩt} + c.c.| ≤ 2A₁.
- The k=0 Reynolds stress is v̂₁⊗conj(v̂₁) + conj(v̂₁)⊗v̂₁. The factor **2 is written explicitly** in every formula that uses A₁ (AUDIT N3.2). It is never absorbed into A₁.
- **G₁ is convention-free.** Numerator and denominator use the same coefficient, so G₁ is a ratio. Only the product G₁A₁ = sup|∇v̂₁| enters any bound (|F| ≤ 2·G₁A₁·A₁). So the certificate should carry **N₁(R) := sup_{r≥R}|∇v̂₁|** directly. A lower bound on A₁ is needed only if the ratio itself is quoted; any single rigorous point evaluation |v̂₁(ξ)|, |ξ| ≥ R, gives one.
- |∇v| denotes the operator norm of the complex 2×2 matrix. The Frobenius norm is ≤ √2× this.

## 1. Setting (MID_EXTERIOR §3)

In r > R, ω̄₁ = e^{x₁/2ν} Σ_{|m|≤M} a_m K_m(βr)e^{imθ}, with β = √(1+4iνΩ)/(2ν), b = Re β, and c = b − 1/2ν (c₁ = 5.852e-3).

Let ω̃ be the same formula on r > R/2. It is real-analytic there.

Envelope bounds from Lemma 3.1, evaluated with **Λ*_m taken at X_{R/2} = bR/2** (valid for all r ≥ R/2):
- (E0) |ω̃(y)| ≤ S·(b|y|)^{−1/2}e^{−c|y|}e^{−(|y|−y₁)/2ν}, with S = Σ|a_m|Λ*_m.
- (E1) |∇ω̃(y)| ≤ S^∇·(b|y|)^{−1/2}e^{−c|y|}e^{−(|y|−y₁)/2ν}, with S^∇ = Σ|a_m|[Λ*_m/2ν + |β|(Λ*_{m−1} + Λ*_{m+1})/2 + 2|m|Λ*_m/R] (Cor. 3.3 with r ≥ R/2).

## 2. Theorem G (PROVED)

Let u := K∗(χ_{|y|>R/2} ω̃), where K(z) = z^⊥/(2π|z|²). For every |x| = r ≥ R and any 0 < δ ≤ ρ ≤ r/2, with δ ≤ ν:

  |∇v̂₁(x)| ≤ P(x) + H_R,

where
- P(x) := ½|ω̃(x)| + e^{δ/ν}·δ·S^∇Φ(r−δ) + log(ρ/δ)·S·Φ(r−ρ) + M/(2πρ²)
- H_R := max_{|ξ|=R} (|∇v̂₁(ξ)| + P(ξ))
- Φ(s) := (bs)^{−1/2}e^{−cs}
- M := ∫_{|y|>R/2}|ω̃| ≤ π^{3/2}√ν·S·b^{−1/2}e^{−cR/2}/c (Lemma 3.4 closed form, applied at radius R/2)

In the form actually used, taking the sup over the angle (the worst case is the centreline x₁ = r):

  **N₁(R) = sup_{r≥R}|∇v̂₁| ≤ 2·sup_{r≥R} P̂(r) + max_{|ξ|=R}|∇v̂₁(ξ)|**

  **P̂(r) = ½SΦ(r) + e·ν·S^∇Φ(r−ν) + S·Φ(r−ρ)·log(ρ/ν) + M/(2πρ²)**   (δ = ν)

Each term is decreasing in r for R ≥ 2ρ ≥ 2νe². So sup_{r≥R}P̂ = P̂(R), a closed-form 1-D evaluation, with ρ ≤ R/2 a free parameter.

**Proof.**

(i) **Harmonic remainder.** In r > R, w := v̂₁ − u is div-free and curl-free (both fields have curl ω̃ there), and decays as r → ∞. So w₁ − iw₂ = f′(z), with f′ holomorphic in |z| > R including ∞. The log (circulation) term of f gives f″ = O(z⁻²), which is single-valued. Also |∇w| = |f″(z)|, since the gradient of a holomorphic field is a conformal matrix. By maximum modulus on the exterior domain (f″(∞) = 0), sup_{r≥R}|∇w| = max_{r=R}|f″| ≤ max_{|ξ|=R}(|∇v̂₁(ξ)| + |∇u(ξ)|). This step needs **no harmonic coefficients**; the trace of ∇v̂₁ on r = R comes from the interior spectral representation of x̄.

(ii) **Singular-integral split.** ∇u(x) = ½Jω̃(x) + PV∫∇K(z)ω̃(x−z)dz, where ∇K(z) = (2π|z|²)⁻¹ [[sin2φ, −cos2φ], [−cos2φ, −sin2φ]]. This matrix has eigenvalues ±1/(2π|z|²), so |∇K| = 1/(2π|z|²), and it has zero mean on circles.
- On |z| < δ: subtract ω̃(x). Then ≤ (1/2π)∫_{|z|<δ}|z|⁻¹ dz·sup_{B_δ(x)}|∇ω̃| = δ·sup_{B_δ(x)}|∇ω̃|.
- Since B_δ(x) ⊂ {|y| > R/2}, ω̃ is smooth there and the cut at R/2 is never crossed.
- On |y| ∈ B_δ(x): |y| − y₁ ≥ (r − x₁) − 2δ and |y| ≥ r − δ. So by (E1), sup_{B_δ} ≤ e^{δ/ν}S^∇Φ(r−δ).

(iii) **Middle annulus δ < |z| < ρ.** ≤ (1/2π)·2π log(ρ/δ)·sup_{B_ρ(x)}|ω̃|, and sup_{B_ρ(x)}|ω̃| ≤ S·Φ(r−ρ) by (E0), using e^{−(·)/2ν} ≤ 1.
- The cut at R/2 enters B_ρ(x) only if ρ > r − R/2. That region is covered because χ ≤ 1 and |χω̃| ≤ |ω̃|.

(iv) **Far part |z| > ρ.** ≤ M/(2πρ²).

(v) **The factor 2.** P(ξ) at |ξ| = R is bounded by P̂(R), and the sup of P over r ≥ R is also bounded by P̂(R). ∎

## 3. Numbers — INDICATIVE only (units of A_ω := S·Φ(R), the vorticity trace amplitude; ν = 0.04, R = 200)

| ρ | far M/(2πρ²) | middle log term |
|---|---|---|
| 10 | 7.7 | 6.0 |
| 20 | 1.9 | 7.4 |
| 30 | 0.85 | 8.6 |

- Best choice ρ ≈ 25–30 gives **P̂(200) ≲ 10·A_ω + e·ν·S^∇Φ(R−ν)**.
- Since S^∇/S ≈ 1/2ν + |β| ≈ 25, the near term is ≈ 2.7·A_ω.
- Total: **N₁(200) ≲ 2(13 A_ω) + max_{r=R}|∇v̂₁|**.
- A₁ contains the algebraic (dipole) part of the velocity, so A_ω/A₁ is NOT known without x̄. The old "G₁ ≈ 0.5" is neither confirmed nor refuted. Its heuristic (Ω/U plus the wake shear) is compatible with the leading term ½|ω|.

## 4. Status and caveats

- **PROVED:** Theorem G, and the convention in §0.
- **Evaluable from finite data:** S, S^∇ (need Λ*_m at bR/2 by interval Bessel), M, P̂(R), and max_{r=R}|∇v̂₁| (interior spectral data on one circle).
- **Precondition:** MID_EXTERIOR flag F1. The a_m must be primary unknowns and never recovered from traces (e^{±312} amplification). Using R/2 in Λ*_m makes this worse, not better: Λ*_m(bR/2) grows for large |m|.
- **Crudeness:** the middle term uses an isotropic sup over B_ρ and discards the transverse Gaussian of the wake. The ≈10× could be tightened to O(1) with an anisotropic (wake-strip) integral. This is not done.
- **Relevance:** ASM_K0N §5 (flux-form coupling W²|g| ≤ 2a₁‖h‖/(1+R)) removes G₁ from the k=0 coupling. Theorem G is needed only for routes that keep the (v₁·∇)v₁ form: ASM_K0 (K0-Z), EXT_BUDGET, and ASM_ETACOUP's M0_k·ΣG_m (whose G_m are ω-gradients, i.e. (E1), not this). Recommendation: prefer the flux form and carry N₁ only if needed.
- **Directive (user):** computation is handed over only when absolutely sure, with referee agreement, that the small computation closes the gap. Here the evaluation of P̂(R) is blocked by F1, so it is not certain to close anything, and nothing was proposed.
