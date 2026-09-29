# MID_TB_THETA: repair of the "harmless" claim in MID_TRUNC_BDRY §2 (middle item mid-tb-theta, prefix mid_tbt_)

This file is pure mathematics. Nothing was run, and no MORNING_RUNS entry is proposed: the gap needs the constants Λ̂_p, Λ^off_p, g_∂, d, c′, and no small run is certain to produce them (they belong to N2e, ff_/ccert_).
It answers referee error 2 on mid-trunc-bdry (MIDDLE_LOG, line 434).

## 1. Retraction
MID_TRUNC_BDRY §2, "Warning", said: "this is harmless for invertibility because it only enters θ". **That sentence is withdrawn.** θ = G·d·c′ < 1 is the invertibility hypothesis of T4′. When ρ_x = 1, the part g_∂·b_bdry of G does not shrink as N grows. So N alone cannot force θ < 1.

**Lemma R0 (the ρ_x = 1 obstruction is real) [PROVED].** Take ρ_x = 1 and g_n = (1+n)². Suppose some P-BC row ℓ has Λ^{(ℓ)}_{1; m m′} ≠ 0 for some |m′| ≤ M. Then

  ‖ℬ_bdry‖ ≥ ν_ℓ (2/L) |Λ^{(ℓ)}_{1;mm′}| · sup_{n>N} (n² − c₀)/(1+n)² → ν_ℓ (2/L)|Λ^{(ℓ)}_{1;mm′}| > 0

as N → ∞, where c₀ := |Λ^{(ℓ)}_{0;mm′}|/((2/L)|Λ^{(ℓ)}_{1;mm′}|).

*Proof.* Take the column e_{k n m′} with n > N. Its single entry in row ℓ is Λ₀ T_n(±1) + Λ₁(2/L)T_n′(±1). Its modulus is ≥ (2/L)|Λ₁|n² − |Λ₀|. Divide by the column weight (1+n)². ∎

So at ρ_x = 1 the upper bound of B1(a) is sharp up to constants: b_bdry = Θ(1). Hence the g_∂-term of θ is bounded below by an N-independent positive number. Whether θ < 1 holds then depends only on the size of g_∂·d·c′, and no a-priori argument settles it. This file does **not** prove that θ < 1 survives an O(1) ‖ℬ_bdry‖ in general. Instead it gives two explicit, checkable versions of T4′.

## 2. Theorem T4″ (T4′ with an explicit boundary budget) [PROVED, conditional on the T4′ inputs]
Keep the notation of MID_TRUNC_BDRY §4. Also define:
- Θ_b := g_b (b_band + ε_c) d c′ (the interior-band part of θ);
- β_∂(N, ρ_x) := max{ (Λ̂₀ (N+2)^{−2} + (2/L) Λ̂₁) ρ_x^{−(N+1)}, Λ^off₀ + (2/L)Λ^off₁ } (the B1(a) bound);
- a margin μ ∈ (0, 1).

**Hypothesis (H∂).**

  g_∂ · (β_∂(N, ρ_x) + η_Λ) · d · c′ ≤ 1 − μ − Θ_b.

**Conclusion.** If κ < 1 and (H∂) holds, then θ ≤ 1 − μ < 1. So DF̃(x̄) is invertible, with the ASM_SCHUR master formula for (a_P, G, d, c′). The Schur inverse bounds pick up a factor 1/μ in place of 1/(1−θ).

*Proof.* By B1(a), b_bdry ≤ β_∂. So G d c′ = Θ_b + g_∂(b_bdry + η_Λ) d c′ ≤ Θ_b + (1 − μ − Θ_b) = 1 − μ. Everything else is T4′ verbatim. ∎

(H∂) makes sense only if 1 − μ − Θ_b > 0. That is exactly the old condition "θ < 1 without the boundary rows", and it is a separate input.

### 2a. Version A: ρ_x > 1 as a hypothesis (the recommended form)
**Corollary A [PROVED].** Assume ρ_x > 1, and let all inputs (Ã, δ_fin, b_band, c_band, ε_c, d, g_b, g_∂) be computed in the ρ_x-weighted norms. Define

  S := 1 − μ − Θ_b − g_∂ d c′ (η_Λ + Λ^off₀ + (2/L)Λ^off₁),
  K := g_∂ d c′ (Λ̂₀/4 + (2/L) Λ̂₁).

If S > 0, then (H∂) holds for every

  N ≥ N_*(ρ_x) := ⌈ ln(K/S) / ln ρ_x ⌉ − 1

(take N_* = 0 if K ≤ S).

*Proof.*
- (N+2)^{−2} ≤ 1/4, so the first term of β_∂ is ≤ (K/(g_∂ d c′)) ρ_x^{−(N+1)}.
- (H∂) holds if each entry of the max satisfies it separately. The Λ^off entry satisfies it because S > 0. The Λ̂ entry needs K ρ_x^{−(N+1)} ≤ 1 − μ − Θ_b − g_∂ d c′ η_Λ. That is implied by K ρ_x^{−(N+1)} ≤ S, since S is smaller.
- Solve for N. ∎

Illustration only (K/S is not known): K/S = 100 gives N_* = 25 at ρ_x = 1.2 and N_* = 48 at ρ_x = 1.1. K/S = 10⁴ gives N_* = 50 at ρ_x = 1.2. These numbers are hand arithmetic, INDICATIVE.

Side conditions that come with ρ_x > 1. They are hypotheses, not proved here:
- (A1) The metric coefficients must be analytic on the Bernstein ellipse E_{ρ_x}, and ε_c must be computed in that norm. For the exponential map r = e^ξ they are entire, so this is only a bookkeeping check.
- (A2) The ξ-tail inverse bound d_ξ (MID_TRUNC_BDRY §6 item 4, MISSING) must be proved at the chosen ρ_x. Raising ρ_x can raise d and c′. In particular, the entries of 𝒞_band go from P-columns n ≤ N to Q-rows j ≤ N + b_ξ. Their weight ratio can grow by up to ρ_x^{b_ξ} if the Y-row weight carries ρ_x^j. So S must be evaluated at the same ρ_x; it is not the ρ_x = 1 value.
- (A3) ρ_x does **not** help the Λ^off term. That term is the φ-off-diagonal coupling (|m′| > M into |m| ≤ M rows) and is independent of n. It must fit in S, through M and ρ_φ. Its decay in M is INDICATIVE only (MID_TRUNC_BDRY §3; referee caveat 4).

### 2b. Version B: ρ_x = 1 with an explicit check
**Corollary B [PROVED].** At ρ_x = 1 with g_n = (1+n)², (H∂) is implied by the N-independent inequality

  g_∂ d c′ · ( max{ Λ̂₀/(N+2)² + (2/L)Λ̂₁, Λ^off₀ + (2/L)Λ^off₁ } + η_Λ ) ≤ 1 − μ − Θ_b.   (Θ₁)

In particular it is implied by the same inequality with Λ̂₀/4 in place of Λ̂₀/(N+2)².

This is a legitimate route, but by R0 it is a genuine numerical condition. It is not a smallness statement. Its left side contains (2/L)Λ̂₁ g_∂ d c′ with 2/L = 0.621 (R = 25) or 0.434 (R = 100). It has to be checked with the actual enclosed constants. If it fails, there are two fixes: go to Version A, or rescale the BC rows (§3).

## 3. A free lever at ρ_x = 1: BC-row scaling [PROVED]
The BC-row Y-weights ν_ℓ are free. Rescale them by ν_ℓ → s ν_ℓ, applied to all P-BC rows at once. Then:
- b_bdry and Λ̂ scale by s;
- the columns of Ã indexed by those rows have weighted column sums divided by ν_ℓ, so g̃_∂ (hence g_∂) scales by 1/s;
- g̃_b, d and c′ do not involve P-BC columns or rows, because B2 shows that the ξ- and time-parts of 𝒞_bdry are zero and its φ-part lives on Q-rows;
- only ‖Ã‖ (and so a_N, κ) can move, and it moves in the wrong direction when s is far from 1.

So the product g_∂·b_bdry (and g_∂·η_Λ) is scale-invariant, and ν_ℓ cannot rescue (Θ₁). **Consequence:** the only genuine levers are ρ_x > 1 (Version A) and making g_∂ d c′ small. This confirms the referee's alternatives are the only two.

## 4. Status
| claim | status |
|---|---|
| "harmless" sentence in MID_TRUNC_BDRY §2 | WITHDRAWN |
| R0: b_bdry = Θ(1) at ρ_x = 1 when Λ₁ ≠ 0 | PROVED |
| T4″ with (H∂), margin μ, 1/μ in the inverse bounds | PROVED (conditional on T4′ inputs) |
| Corollary A: N ≥ ⌈ln(K/S)/ln ρ_x⌉ − 1 suffices, if S > 0 | PROVED (conditional on A1–A3) |
| Corollary B: explicit N-independent check (Θ₁) at ρ_x = 1 | PROVED, but it is a numerical condition and is NOT known to hold |
| ν_ℓ scaling cannot fix (Θ₁) | PROVED |
| θ < 1 at ρ_x = 1 in general | NOT PROVED (and cannot follow from N → ∞, by R0) |
| numbers N_* above | INDICATIVE (illustrative K/S) |

## 5. What remains
1. Λ̂_p, Λ^off_p, η_Λ: need interval enclosures of Lam (N2e). This is MISSING, as before.
2. g_∂, d, c′ and Θ_b at the chosen ρ_x. The ξ-tail bound d_ξ at ρ_x > 1 (A2) is MISSING.
3. The Λ^off budget in S needs a proved φ-decay of the conjugated DtN. It is INDICATIVE only.
4. Referee caveat 3 (scalar rows must be supported in P for the k-diagonality step) is not addressed here. It carries over as a hypothesis of T4″.
