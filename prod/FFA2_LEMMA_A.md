# FFA2_LEMMA_A — repair of FFA_LEMMA_A §2, §3, §4 (item ff3-lemmaA-fix, prefix ffa2_, Sept 25)

The work is purely mathematical. The only computation was evaluating the closed-form constants in double precision, which took under a second.
**No MORNING_RUNS entry is proposed.** None of the remaining gaps can be closed by a small computation.
Notation, units, (K), N_k, P_q, H̄ and G-type bounds are as in FFA_LEMMA_A.md. The constants are k = 12.5 and Ŵ² = (1+r)(1+min(r−x₁,1)).

---
## 1. (A-Lamb) with both layers  [PROVED]

Let φ = a·b on the annulus A = {R₀<|y|<R}. Distributionally, ∂_{z_j}E_ij = 0: column i is δ_{ij}s − ∂_i∂_jΦ, and its divergence is ∂_i s − ∂_iΔΦ = 0.
E is symmetric, so ∂_{y_j}E_ij(x−y) = 0 as well. The divergence theorem on A, with outward normal n, gives

  ∫_A E(x−y)∇φ(y)dy = ∮_{|y|=R} E(x−y)(y/R)φ dS − ∮_{|y|=R₀} E(x−y)(y/R₀)φ dS.

The singularity is E ~ log|z|, because kK₁(kr) − 1/r is bounded. ∇E = O(|z|⁻¹) is integrable, so the step is legitimate for x ∈ A as well (excise B(x,ε) and let ε → 0; the small circle contributes O(ε log ε)).

**The outer layer is present under (D-in), where the sources are cut off at R.** It cancels exactly only if the sources continue into r > R (D-ext) with φ continuous across r = R. In that case the ∇φ part of the exterior sources contributes −∮_{|y|=R}E(y/R)φ (the outward normal of {r>R} is −y/R), and the decay of φ at infinity kills the boundary term there. The exterior then contributes only its Lamb volume part ω_b a^⊥ + ω_a b^⊥ over r > R, which in turn needs D-ext decay. Without D-ext, the outer layer must be kept.

**Layer bound.** For any circle |y| = ρ and any x, FFA §4 (arc-length lemma, (K) with e^{−kg} ≤ 1, and the kr ≤ 1 refinement) gives ∮_{|y|=ρ}‖E(x−y)‖dS ≤ G(ρ), where
  G(ρ) = ½[2√(π/2) + 4 + log(2kρ) + 4√(πk/2)√(2ρ) + √(π/2)].
The derivation uses nothing about R₀ except the radius, so it applies verbatim at ρ = R.
On |y| = R we have |a·b| ≤ a₁²Ŵ⁻² ≤ a₁²/(1+R). Since K_Γ(ρ) := G(ρ)/(1+ρ), for all x:

  **sup|u| ≤ 2a₁d₁K(2,R₀) + a₁²[K_Γ(R₀) + K_Γ(R)].**

**Correction to the requested formula.** The requested form was K_Γ(R₀) + K_Γ(R)·(1+R₀)/(1+R). That form counts the 1/(1+R) weight twice, because K_Γ(R) already contains it. It would therefore understate the outer layer by the factor (1+R₀)/(1+R), and it is wrong.
The correct coefficient is K_Γ(R₀) + K_Γ(R). Since K_Γ(ρ) ~ 2√(πk)ρ^{−1/2}, the outer layer is ≈ √(R₀/R) times the inner one.

| ρ | 25 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|
| K_Γ(ρ) | 2.683 | 1.884 | 1.318 | 0.922 | 0.646 |

Examples:
- R₀ = 25, R = 100: a₁² coefficient 2.683 + 1.318 = 4.00.
- R₀ = 50, R = 200: a₁² coefficient 1.884 + 0.922 = 2.81.
- R₀ = R (the "take R₀ = R" option): 2K_Γ(R) and an empty volume term. That option needs D-ext for all r > R anyway.

The coupling version becomes K(2,R₀)(a₁^{v̄}d₁^{h} + a₁^{h}d₁^{v̄}) + [K_Γ(R₀) + K_Γ(R)]a₁^{v̄}a₁^{h}.

## 2. Lemma A0: the middle wake zone in full  [PROVED; the constant 4q/(q−1) is CONFIRMED]

Wake part, in polar coordinates z = x − y = ρe_φ, restricted to ρ ≥ 1 (ρ < 1 is the near part). There 2 + 1/(2kρ) ≤ 2 + 1/(2k), so

  W(x) ≤ C₀ ∫_{−π}^{π}∫_1^∞ e^{−2kρ sin²(φ/2)} ρ^{1/2} H̄(|x − ρe_φ|) dρ dφ,  C₀ = (2π)⁻¹√(πk/2)(2 + 1/(2k)),

with |f| ≤ S·H̄ and S factored out.

**Middle zone M = {|x|/2 < ρ < 2|x|}.** The integrand is nonnegative, so Tonelli allows any order of integration. The φ-Gaussian has a ρ-dependent width, and it cannot be pulled out as it stands. The steps are:
1. On M we have ρ > |x|/2, so e^{−2kρ sin²(φ/2)} ≤ e^{−k|x| sin²(φ/2)}. This factor is now independent of ρ.
2. On M we have ρ^{1/2} ≤ √(2|x|).
3. For fixed φ: |x − ρe_φ| ≥ |⟨x − ρe_φ, e_φ⟩| = |⟨x,e_φ⟩ − ρ|. H̄ is nonincreasing, so ∫_M H̄(|x−ρe_φ|)dρ ≤ ∫_ℝ H̄(|t|)dt. Here ∫_ℝ H̄(|t|)dt = 2[R₀(1+R₀)^{−q} + (1+R₀)^{1−q}/(q−1)] ≤ 2q/(q−1)·(1+R₀)^{1−q} ≤ 2q/(q−1)·R₀^{1−q}.
4. The φ-integral uses sin(φ/2) ≥ |φ|/π: ∫_{−π}^{π} e^{−k|x| sin²(φ/2)}dφ ≤ ∫_ℝ e^{−k|x|φ²/π²}dφ = √(π³/(k|x|)).

Multiplying these together: M ≤ C₀·√(2|x|)·√(π³/(k|x|))·2q/(q−1)·R₀^{1−q} = C₀√(π³/(2k))·[4q/(q−1)]R₀^{1−q}. The factor |x| cancels, and √2·√(π³/k) = 2√(π³/(2k)).
So the middle-zone coefficient is **4q/(q−1)**, as claimed.

The other two zones were re-derived with the same normalisation, and both FFA constants are confirmed:
- **ρ ≤ |x|/2.** |y| ≥ max(R₀,|x|/2), and ∫_0^{|x|/2}ρ^{1/2}·√(π³/(2kρ))dρ = √(π³/(2k))|x|/2. Then (|x|/2)(1+max(R₀,|x|/2))^{−q} ≤ R₀^{1−q}, giving coefficient 1.
- **ρ ≥ 2|x|.** |y| ≥ ρ/2, the Gaussian φ-bound gives √(π³/(2kρ)), and ρ^{1/2}ρ^{−1/2} = 1. So ∫H̄(ρ/2)dρ = 2∫H̄ ≤ 2q/(q−1)R₀^{1−q}.

The total is 1 + 6q/(q−1), and C₀√(π³/(2k)) = (π/4)(2 + 1/(2k)). K(q,R₀) of FFA §2 is therefore unchanged. (If |x| < 2, part of M lies in ρ < 1, which only helps.)

## 3. The Ŵ comparison in Lemma A3, and restated A1′  [PROVED in one-sided form; the two-sided "2×" claim was FALSE]

Let y ∈ B(x,ρ) with ρ ≤ (1+r)/2, where r = |x|. Then:
- (1+|y|)/(1+r) ∈ [1/2, 3/2].
- m := min(r − x₁, 1) ∈ [0,1], so (1+m(y))/(1+m(x)) ∈ [1/2, 2]. This holds for any pair of points, including across the wake edge r − x₁ ≈ 1 and anywhere in the wake. No smallness of ρ is needed for this.

Hence Ŵ(y)²/Ŵ(x)² ∈ [1/4, 3], so **Ŵ(y) ≥ Ŵ(x)/2 on B**. The ratio can reach √3 upward, and sup_B Ŵ / inf_B Ŵ can reach √6 ≈ 2.45. The statement "varies by at most 2×" is false as a two-sided statement.
A3 uses only the lower bound: sup_B Ŵ^{−p} ≤ 2^p Ŵ(x)^{−p}. The factor 2 cannot be improved near the wake edge unless ρ ≲ 1, since r − x₁ is 2-Lipschitz. A smaller ρ therefore does not help, and ρ ≤ (1+r)/2 is kept.

A3 constant, re-derived:
- Newtonian part: gradient at the centre ≤ ρS and sup on B ≤ Sρ², where S = sup_B|∇ω| and ∫_{B(0,1)}|log| = π/2.
- Harmonic part: |∇h(x)| ≤ (2/ρ)sup_{∂B}|h| ≤ (2/ρ)(sup_B|v| + Sρ²).

This gives |∇v_j(x)| ≤ 3ρS + (2/ρ)sup_B|v_j|, which confirms FFA. With sup_B|∇ω| ≤ 4b₁Ŵ(x)⁻² and sup_B|v| ≤ 2a₁Ŵ(x)⁻¹:

  |∇v_j(x)| ≤ 12ρb₁Ŵ⁻² + 4a₁Ŵ⁻¹/ρ.

The minimum is at ρ* = √(a₁Ŵ(x)/(3b₁)), with value 8√3·√(a₁b₁)Ŵ^{−3/2} = 13.86√(a₁b₁)Ŵ^{−3/2}.

**A1′ (restated).** |∇v̄₁(x)|_F ≤ A₁′Ŵ(x)^{−3/2} with A₁′ = 8√6·√(a₁b₁) ≈ 19.60√(a₁b₁). This is the same number as in FFA, now with a proof. It holds for every x with R₀ ≤ |x| ≤ R that satisfies both conditions below:
- (i) ρ* ≤ (1+r)/2. Since Ŵ ≤ √(2(1+r)), this is guaranteed when a₁/b₁ ≤ (3/(4√2))(1+R₀)^{3/2}. For example, at R₀ = 25 the bound is a₁/b₁ ≤ 94.
- (ii) B(x,ρ*) ⊂ {1 < |y| ≤ R}, that is, ρ* ≤ R − r. The inner side is automatic: |y| ≥ (r−1)/2 > 1 for r > 3, and the region r < R₀ is still certified by X.

If (i) fails, take ρ = (1+r)/2. The bound becomes 6(1+r)b₁Ŵ⁻² + 8a₁Ŵ⁻¹/(1+r), still explicit but with a worse weight.
If (ii) fails (x within ρ* of r = R), the bound needs D-ext and is **open**. In (A-grad), the source region should then be taken as R₀ < r < R − ρ*_max, and the leftover shell handled by the (A-Lamb) route, which needs no A3.

## 4. Verified vs estimated
- **Proved by hand:**
  - The divergence-theorem identity with both layers, and the exact condition under which the outer layer cancels.
  - The layer bound at ρ = R, and the corrected coefficient K_Γ(R₀) + K_Γ(R).
  - All three wake zones of A0: the middle zone 4q/(q−1) is confirmed, so K(q,R₀) is unchanged.
  - The one-sided comparison Ŵ ≥ Ŵ(x)/2 on B, and the A3 constants 3ρ, 2/ρ.
  - A1′ = 8√6√(a₁b₁) under conditions (i) and (ii).
- **Evaluated numerically (double precision, closed forms only):** the K_Γ table and 8√3 and 8√6.
- **Not available:** a₁, b₁, d₁ at Re = 50, since there is no certified orbit. So condition (i) and the final numeric size of the bound are unchecked.

## 5. What remains
1. D-ext (G7/H1). This affects both the outer-layer cancellation option and A3 near r = R.
2. The weighted bound sup Ŵ|u| and the ∂_r u trace at r = R (FFA §6.2).
3. The FFA §6 items 3 and 4 are unchanged.
