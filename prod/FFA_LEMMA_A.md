# FFA_LEMMA_A — Lemma A (K_ext) repaired (item ff3-lemmaA, prefix ffa_, Sept 25)

Purely mathematical. The only computation was a check of a few seconds: a finite-difference check of the tensor formula,
a random-sample check of the kernel bound, and evaluation of the closed-form constants. **No MORNING_RUNS entry is
proposed.** No computation closes the remaining gaps (§6); they need mathematics.

Units: cylinder radius 1, U∞ = e₁, ν = 0.04 (Re = 50 on diameter), k := 1/(2ν) = 12.5. Ŵ² = (1+r)(1+min(r−x₁,1)) as in ASM_YNORM §2.
Per-harmonic X-seminorms (k = 1 part of a, b, d): a₁ = sup Ŵ|∇ψ₁| = sup Ŵ|v₁|, b₁ = sup Ŵ²|∇ω₁|, d₁ = sup Ŵ³|ω₁| (these are ≤ a/ρ, b/ρ, d/ρ).

It fixes the four defects that FF_CONSTANTS §1 lists: (3) validity only for |x| ≤ R₀/2; (2) A₁² instead of A₁·(gradient);
(1) an assumed Oseen decay of v̄₁; (4) unproved kernel bounds.

---
## 1. The Oseen tensor: explicit formula and a bound valid for every z ≠ 0  [PROVED]

Steady Oseen system: −νΔu + ∂₁u + ∇p = f, div u = 0 in ℝ², with u = E ∗ f.
Let s(z) = (2πν)⁻¹ e^{kz₁} K₀(k|z|). Substituting u = e^{kz₁}w turns the equation into −ν(Δ − k²)w, and (Δ − k²)K₀(k|z|) = −2πδ, so s solves (−νΔ + ∂₁)s = δ.
Set E_ij = δ_ij s − ∂_i∂_jΦ with ∂₁Φ = (2π)⁻¹(log r + e^{kz₁}K₀(kr)) and ΔΦ = s. This is consistent: Δ(e^{kz₁}K₀) = 2k∂₁(e^{kz₁}K₀) − 2πδ.
Differentiating, with c = cos θ, σ = sin θ, M = [[c, σ],[σ, −c]] (a symmetric reflection, eigenvalues ±1):

  **E(z) = (2π)⁻¹ [ k e^{kz₁}K₀(kr)·I + ( k e^{kz₁}K₁(kr) − 1/r )·M ].**

This is the 2D Oseen tensor of Oseen (1927) and Galdi, *An Introduction to the Mathematical Theory of the NSE*, 2nd ed. (2011), §VII.3. The derivation above is self-contained, so no equation number from Galdi is load-bearing. Galdi's asymptotics |E| = O((|z|(1+|z|−z₁))^{−1/2}) are consistent with it.
Check (seconds): the columns are divergence-free to 1e-9, and curl((−νΔ+∂₁)E) vanishes to finite-difference accuracy, so the right-hand side is a pure pressure gradient.

Since M has eigenvalues ±1, the operator norm is exactly ‖E‖ = (2π)⁻¹[k e^{kz₁}K₀ + |k e^{kz₁}K₁ − 1/r|].

**Bessel bounds (proved).** DLMF 10.32.9 gives e^tK_ν(t) = ∫₀^∞ e^{−t(cosh u−1)}cosh(νu)du. Substitute w = cosh u − 1 and use du = dw/√(w(w+2)) ≤ dw/√(2w):
  e^tK₀(t) ≤ √(π/(2t)),  e^tK₁(t) ≤ √(π/(2t))(1 + 1/(2t))  for all t > 0.
With e^{kz₁} = e^{kr}e^{−kg}, where g := |z| − z₁ ≥ 0, and |a − b| ≤ max(a, b) for a, b ≥ 0:

  **(K) ‖E(z)‖ ≤ (2π)⁻¹ [ |z|⁻¹ + e^{−k(|z|−z₁)} √(πk/(2|z|)) (2 + 1/(2k|z|)) ]  for every z ≠ 0.**

(K) makes no assumption about the direction of z: the lateral and downstream cases are covered by the exact factor e^{−kg}. A check on 2·10⁴ random z with |z| ∈ [1e-3, 1e3] gives max ‖E‖/bound = 1.0000, so the bound is sharp in the far wake.
This replaces the unproved statements "potential part ≤ (2π)⁻¹|z|⁻¹" and "wake part ≤ e^{−kR₀/2}". The second of these is false for x downstream of the sources.
Refinement used for the layer term in §4: for kr ≤ 1, |k e^{kz₁}K₁ − 1/r| ≤ 4k. Proof: 1 − tK₁(t) = ∫₀^t sK₀(s)ds ≤ (2/3)√(π/2)t^{3/2} (DLMF 10.29.4 gives (zK₁)′ = −zK₀), and |e^{tc} − 1| ≤ (e−1)t.

## 2. Convolution lemma, valid for all x ∈ ℝ²  [PROVED]

**Lemma A0.** Let f be supported in |y| > R₀ ≥ 2 with |f(y)| ≤ S(1+|y|)^{−q}, q > 1, and let k ≥ 1. Then u = E∗f satisfies

  sup_{x∈ℝ²} |u(x)| ≤ S·K(q,R₀),
  K(q,R₀) = N_k(1+R₀)^{−q} + [ P_q + (π/4)(2 + 1/(2k))(1 + 6q/(q−1)) ] R₀^{1−q},
  N_k = 1 + √(πk/2)(4/3 + 1/k),  P_q = ½B(½, (q−1)/2).

Proof sketch (each step elementary):
- **Near part, |x−y| < 1.** Integrate (K) over the unit disc: ∫₀¹[1 + √(πkr/2)(2 + 1/(2kr))]dr = N_k, multiplied by sup|f| ≤ S(1+R₀)^{−q}. The 2D singularities r⁻¹ and r^{−3/2} are integrable. This is the fix for "only |x| ≤ R₀/2".
- **Potential part.** Apply Hardy–Littlewood rearrangement to the radially decreasing kernel |z|⁻¹. The rearrangement of h = (1+|y|)^{−q}1_{|y|>R₀} is h*(ρ) = (1+√(ρ²+R₀²))^{−q} ≤ (ρ²+R₀²)^{−q/2}. This gives (2π)⁻¹∫|x−y|⁻¹h ≤ ∫₀^∞(ρ²+R₀²)^{−q/2}dρ = P_q R₀^{1−q}, uniformly in x.
- **Wake part.** Take polar coordinates z = ρe_φ about x. Then g = 2ρ sin²(φ/2), and sin(φ/2) ≥ |φ|/π gives ∫e^{−2kρ sin²(φ/2)}dφ ≤ √(π³/(2kρ)). Split into three zones:
  - ρ ≤ |x|/2: here |y| ≥ max(R₀, |x|/2), which contributes ≤ 1·R₀^{1−q}.
  - ρ ≥ 2|x|: here |y| ≥ ρ/2, which contributes ≤ 2∫₀^∞H̄ ≤ 2q/(q−1)·R₀^{1−q}.
  - |x|/2 < ρ < 2|x|: use |y| ≥ |⟨y, e_φ⟩| = |⟨x, e_φ⟩ − ρ|, so the ρ-integral of H̄(|y|) is ≤ ∫_ℝH̄ ≤ 2q/(q−1)·R₀^{1−q}, with ρ^{1/2} ≤ √(2|x|). This contributes ≤ 4q/(q−1)·R₀^{1−q}.

  Here H̄(s) = (1+max(R₀,s))^{−q}. The zone totals multiply √(π³/(2k)), and the (K) prefactor (2π)⁻¹√(πk/2)(2+1/(2k)) then turns the product into (π/4)(2+1/(2k)).
  The direction-free rearrangement bound diverges for q ≤ 3/2 and is 9× worse at q = 2, R₀ = 100.

Values at k = 12.5 (N_k = 7.26, wake coefficient (π/4)(2.04)(1+6q/(q−1))):

| q | R₀=25 | 50 | 100 | 200 | scaling |
|---|---|---|---|---|---|
| 5/4 | 24.4 | 20.5 | 17.2 | 14.5 | R₀^{−1/4} |
| 3/2 | 6.67 | 4.70 | 3.31 | 2.34 | R₀^{−1/2} |
| 2 | 0.907 | 0.451 | 0.225 | 0.112 | R₀^{−1} |

**Honesty about the physics.** The response does NOT stay small downstream. A Reynolds-stress force produces an Oseen wake of size ~|x|^{−1/2}, and the sup over all x is attained near the source region or in its wake. The old claim that the wake part is negligible held only for x upstream of the sources.

## 3. Decay of v̄₁ beyond R₀ taken from the certificate norm  [PROVED for R₀ ≤ r ≤ R; OPEN for r > R]

(D-in) On R₀ ≤ r ≤ R, the definitions of the seminorms give |v̄₁| ≤ a₁Ŵ⁻¹, |ω̄₁| ≤ d₁Ŵ⁻³ and |∇ω̄₁| ≤ b₁Ŵ⁻². This holds for x̄ and also for any perturbation h ∈ X. Since Ŵ² ≥ 1+r, Ŵ^{−p} ≤ (1+r)^{−p/2}. Nothing about Oseen rates is assumed. The decay is algebraic, and it is exactly what X certifies.
(D-ext) For r > R, where the certificate's sups end, the same bounds are needed for the DtN extension of the trace. That is ASM G7 / H1: the exterior Oseen-periodic operator in Ŵ-weights. **Open.** What is proved:
  - |ω₁| is a subsolution of νΔ − ∂₁. Kato's inequality gives (νΔ−∂₁)|ω| ≥ Re(sgn ω̄ · iΩω) = 0, so the maximum principle gives |ω₁(x)| ≤ max_{r=R}|ω₁| for r ≥ R, using exponential decay at ∞ (Re κ > k when Ω ≠ 0).
  - **Obstruction.** Every positive supersolution of νΔ − ∂₁ with wake decay is ≍ e^{−2kR} relative on the upstream side of r = R. The explicit calculation: r^{−α}e^{−β(r−x₁)} is a supersolution for β ≤ k, α ≤ νβ and r ≥ (να²+2α)/(½−α). So comparison against algebraic Ŵ-data loses e^{R/ν}. Weighted decay beyond R therefore needs the exterior Green representation, not the maximum principle.
  - **Hence:** take R₀ = R and treat r > R under (D-ext), or state Lemma A for sources in R₀ < r < R, which is proved, plus a separate r > R term that inherits G7.
  - **Note.** For the fixed approximate orbit x̄ (not for h), the extension is an explicit Bessel series. |ω̄₁| ≤ e^{x₁/(2ν)} Σ|c_m| K_m(Re κ r) via |K_m(z)| ≤ K_m(Re z) (from the integral representation) is rigorous but inherits the same upstream factor. Not usable unless the upstream trace is exponentially small, which X does not encode.

**Lemma A3 (gradient of v from X; this is how A₁′ is obtained) [PROVED].** For a ball B(x,ρ) inside the certified region with ρ ≤ (1+|x|)/2:
|∇v_j(x)| ≤ 3ρ sup_B|∇ω| + (2/ρ) sup_B|v_j|.
Proof: split v_j = Newtonian potential of −∂_jω on B (using log(|z|/2ρ)) + a harmonic part. The gradient estimate |∇h(x)| ≤ (2/ρ)sup_{∂B}|h| holds for harmonic h, and ∫_{B(0,1)}|log r| = π/2.
Ŵ varies by ≤ 2× on B, so optimising ρ gives |∇v̄₁| ≤ A₁′Ŵ^{−3/2} with A₁′ = 8√6·√(a₁b₁) ≈ 19.6√(a₁b₁) (Frobenius).
Only the weight Ŵ^{−3/2} is available, not Ŵ⁻²: sup-norm control of ∇v from ω fails (Calderón–Zygmund), so it cannot be better without adding ∇v to X.

## 4. Lemma A (repaired)

Exterior k = 0 forcing from the ±1 harmonics: f = −[(a·∇)b + (b·∇)a] with a = v₁, b = v₋₁ = v̄₁*. The coupling term has the same structure, with b = h₋₁. The support is R₀ < |y| (< R under D-in). The response is the free-space Oseen particular solution u = E∗f, whose trace and ∂_r-trace at r = R make up the DtN defect.

**(A-grad) The requested form, A₁·sup|∇v₁|.** If |v₁| ≤ A₁Ŵ⁻¹ and |∇v₁| ≤ A₁′Ŵ^{−m} on the support, then |f| ≤ 2A₁A₁′(1+r)^{−(1+m)/2}, and for **all x**:
  sup|u| ≤ 2A₁A₁′·K((1+m)/2, R₀).
  - With m = 3/2 from Lemma A3 (q = 5/4): sup|u| ≤ 2·19.6·K(5/4,R₀)·a₁^{3/2}b₁^{1/2} = **674 a₁^{3/2}b₁^{1/2} at R₀ = 100** (957 at R₀ = 25).
  - With m = 2 (q = 3/2), which needs sup Ŵ²|∇v| added to X: sup|u| ≤ **6.63 A₁A₁′** at R₀ = 100 (13.3 at R₀ = 25).

**(A-Lamb) Recommended; uses only the existing X.** Use (a·∇)b + (b·∇)a = ∇(a·b) + ω_b a^⊥ + ω_a b^⊥. The gradient part is pure pressure: E∗∇ = 0 because ∂_jE_ij = 0 and E is symmetric. With a sharp cutoff it leaves only a single layer, −∮_{|y|=R₀}E(x−y)n(y)(a·b)(y)dS. So for all x:
  sup|u| ≤ 2a₁d₁·K(2,R₀) + a₁²·K_Γ(R₀),
  K_Γ(R₀) = ½[2√(π/2) + 4 + log(2kR₀) + 4√(πk/2)√(2R₀) + √(π/2)]/(1+R₀).
  - The volume part uses |ω₁||v₁| ≤ a₁d₁Ŵ⁻⁴ ≤ a₁d₁(1+r)⁻².
  - For the layer: |a·b| ≤ a₁²/(1+R₀) on the circle. The arc of the circle inside B(x,s) has length ≤ πs, so ∮F(|x−y|) ≤ π∫₀^{2R₀}F for decreasing F. The circle integral of ‖E‖ uses the kr ≤ 1 refinement of §1, because r⁻¹ is not integrable on a curve.

| R₀ | 25 | 50 | 100 | 200 |
|---|---|---|---|---|
| K(2,R₀) (coefficient of 2a₁d₁) | 0.907 | 0.451 | 0.225 | 0.112 |
| K_Γ(R₀) (coefficient of a₁²) | 2.68 | 1.88 | 1.32 | 0.92 |

The layer term dominates and decays only like R₀^{−1/2}. It comes from the top and bottom of the circle, where the circle runs parallel to the flow. It could be reduced by using the off-wake factor 2 in Ŵ² and keeping e^{−kg} (not done).

The coupling (Z₀) version uses the same bilinear bound, with (a₁, d₁) of v̄₁ and those of h: sup|u| ≤ K(2,R₀)(a₁^{v̄}d₁^{h} + a₁^{h}d₁^{v̄}) + K_Γ a₁^{v̄}a₁^{h}.
The old "K_ext = 2.4" / "0.82" and the "≲ 0.02" coupling are **withdrawn**. They rested on the four defects above.

## 5. Verified vs estimated
- **Proved (hand):** the tensor formula and exact norm; the Bessel bounds; (K); Lemma A0 with explicit constants; (D-in); Lemma A3; the Lamb reduction and layer bound; the Kato maximum-principle bound beyond R; the supersolution obstruction.
- **Checked numerically (seconds, floating point, not interval arithmetic):** the finite-difference checks of E; the sample check of (K), which confirms tightness; the tabulated constants (closed forms evaluated in double precision, with ample margin relative to rounding).
- **Not done / estimated:** no values of a₁, b₁, d₁ at Re = 50. The FD orbit has residual 52 and there is no spectral orbit, so no numeric coupling size is claimed.

## 6. What remains (all mathematics)
1. **(D-ext)** Weighted decay of the DtN extension for r > R (G7/H1). Without it, Lemma A covers sources only in R₀ < r < R.
2. **The weighted bound sup Ŵ(x)|u(x)|** (the X-norm needs it, not just an unweighted sup), and the bound on ∂_r u at r = R for the DtN-row defect. In ψ-ω form, the layer kernel is s (log-singular), which is easier than E.
3. **Linearization about the free stream beyond R₀ instead of about v̄₀.** The deficit (v̄₀ − e₁)·∇ is an extra perturbation, of size ~D/√(4πνr) (Lemma B / B1).
4. **The k ≥ 1 ← 0, 2 exterior entries** (FF_CONSTANTS §2). The same A0 machinery applies with the time-periodic kernel (ikΩ + Oseen). There K₀(κr) has Re κ > k, so the bounds carry over with k → Re κ in the decay and |κ| in the prefactors. Not written.
