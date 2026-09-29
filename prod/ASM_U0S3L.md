# ASM_U0S3L: removing the last ln r in D₁ (asm_u0s3l_, round 1, awaiting referee)
Pure math. Nothing was run. No MORNING_RUNS entry. Notation follows ASM_U0S2: W² = (1+r)(1+s), s = |x|−x₁, ℓ = ln(1+r), u₁ ⊃ Φ*g₂, |g| ≤ W⁻² (Y₀ sup part), Fix(S) data (g₂ even in y₂).
Only standard Oseen kernel facts are used: Φ ≥ 0, and a two-sided Gaussian bound Φ(z) ≥ c_Φ z₁^{−1/2} for z₁ ≥ 1, |z₂| ≤ √z₁ (c_Φ > 0 depends on ν; it is not extracted).

## 1. Option (a) is FALSE: u₁ does not gain 1/(1+ℓ) [PROVED, modulo the standard lower bound for Φ]
Take g₂ = W⁻² (and g₁ = 0). This data is positive, even in y₂ and smooth at every scale ≥ 1, so it lies in Y₀ together with every Hölder row, including Y0R's wake-scale row. Put x = (x₁, 0) with x₁ ≥ 4.
- Restrict the integral to y₁ ∈ (x₁/2, x₁−1) and |y₂| ≤ √(x₁−y₁). There √(x₁−y₁) ≤ √y₁, so s(y) ≤ y₂²/(2y₁) ≤ 1/2 and g₂(y) ≥ (2/3)(1+x₁)⁻¹.
- With τ = x₁−y₁, Φ(x−y) ≥ c_Φ τ^{−1/2}.
- Hence u₁(x) ≥ c_Φ (2/3)(1+x₁)⁻¹ ∫₁^{x₁/2} τ^{−1/2}·2√τ dτ = (4/3)c_Φ (x₁/2 − 1)/(1+x₁) ≥ c_Φ/6 for x₁ ≥ 4.
So u₁ is bounded below by a positive constant along the whole wake axis, and A₁^L := sup(1+ℓ)|u₁| = ∞. The log-weakened pair (A₁^L, D₁^L) cannot be delivered by A. A matching upper bound (ASM_U0S2 §4) shows that A₁ = sup|u₁| is exactly the right order: u₁ = Θ(1) in the wake.

## 2. Option (b) is FALSE: V-a moment data does not remove the alignment [PROVED]
The ln r in ∂₁Φ*g₂ at a point x comes from sign-aligning g₂ with ∂₁Φ(x−·) on dyadic shells of scale 2^k, 1 ≤ 2^k ≤ √r (ASM_U0S2 §4, ASM_Y0R). Moment (V-a) conditions are finitely many linear functionals m_i(g) = ∫p_i g with polynomial p_i.
- Let g_adv be the aligned datum for x, with ‖g_adv‖_{Y₀} ≤ 1 and W²∂₁u₁(x) ≥ c ln r.
- Fix a ball B = B(0, 2R₀) ∩ E and bump functions φ_i ∈ C_c^∞(B), Fix(S)-symmetrised, with m_i(φ_j) = δ_ij. This is possible because the p_i are linearly independent on any open set.
- The corrected datum g = g_adv − Σ m_i(g_adv)φ_i has all moments zero (or equal to any prescribed V-a values). Its norm is ≤ 1 + C_B·max_i|m_i(g_adv)|, which is bounded when the m_i are finite on Y₀ (the premise of V-a). Otherwise V-a is not a constraint on Y₀ at all.
- The correction changes ∂₁u₁(x) by at most C·sup_{y∈B}|∂₁Φ(x−y)| = O(r^{−3/2}) = o(W⁻²).
So moment-constrained data still gives W²|∂₁u₁(x)| ≥ c ln r − o(1). Moments are coarse-scale information and cannot see the scales 1..√r where the log is generated.

## 3. D₁^L with A₁ is a genuine obstruction for the representative G′ [PROVED for G′; ESTIMATED for the gauge-invariant Y₀ norm]
- For the polarised Lamb row we need sup W²|u₁∂₁v| ≤ C‖u‖‖v‖, where u and v are independent.
- Take u from §1 (u₁ ≥ c_Φ/6 near the axis point x) and v from §2 (W²|∂₁v₁(x)| ≥ c ln r). Both are admissible.
- Then W²|u₁∂₁v₁|(x) ≥ (c_Φ c/6) ln r, so the Lamb representative G′ = −(u·∇v)^⊥ has sup W²|G′| = ∞ over the unit ball. The product estimate cannot close in (A₁, D₁^L), or in any pair where A₁ has no decay.
- The gauge freedom G′ + ∇^⊥q does not obviously help. Near x, u₁ ≈ const = L, and the leading flux L∂₁v^⊥ re-gauges to L(ω_v, 0). That brings back the ω-weight, i.e. the r^{1/2} gap of RBWB. So the Y₀-norm itself is ESTIMATED to be infinite. This part is not proved.

## 4. Verdict and what closes it
- PROVED: A₁^L = ∞ (§1); moment data cannot remove the log (§2); (A₁, D₁^L) cannot close the Lamb j=0 row for the representative G′ (§3).
- The log is a data-REGULARITY phenomenon at scales 1..√r, not a decay phenomenon. The only mechanism that removes it is a condition at those scales. This is exactly ASM_Y0R's wake-scale Hölder row [G]_{W²} (|Δ| ≤ √(1+r)). The g₂ = W⁻² example in §1 satisfies that row, so the row does not disturb A₁ = Θ(1). That is consistent, because Y0R needs D₁ (no log) and not A₁^L.
- Recommendation: drop the D₁^L / A₁^L option and the V-a option for this gap. Keep Y0R's row as the single route. Remaining work belongs to Y0R: a rigorous C_A with the wake-scale row (explicit c, C in the Gaussian bound for ∂₁Φ), A₂'s ∂E half, N2 in the new Y₀, and Γ_R.
- Not extracted: c_Φ (standard; the constant is needed only for the sign of the conclusion, not for any certificate).
