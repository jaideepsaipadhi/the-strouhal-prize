# 114 — k = 0 exterior about the steady wake: vorticity / stream-function formulation

2026-09-28, round v22. Owned files: this doc, `scripts/wk0sf_barrier.py`, `scripts/wk0sf_barrier_R{30,100,1000}_*.log/json`. 02 is untouched. All numbers are float and **IND**. The base flow is the Oseen far wake with drag F = 1.362 (C_D = 1.36, Re = 65, ν = 2/65). This is **ASSUMED**, as in 110/111:
- deficit d = A x^{-1/2}e^{-η²}, A = 2.187
- plus the potential source
- ū₂ from continuity

**Verdict.** The formulation removes pressure exactly and gives a *proved* bounded reference inverse, with norm ≤ 1, in a wake-parabolic weighted sup norm, by the comparison principle. The Biot–Savart remainder u·∇ω̄ is **not < 1**. Its majorant is ≥ 140–630 at every R₁ ∈ {30, 100, 1000}, even with the Biot–Savart integral truncated at 10R₁. The untruncated majorant is **+∞**, and I prove that for *every* positive weight in which the reference inverse is bounded (§4). The failure is R₁-independent because the wake is self-similar. **k = 0: NOT CLOSED. It fails structurally in every positive-weight (absolute-value) norm.**

## 1. Formulation [exact]

The unknown is ω = −Δψ with u = ∇^⊥ψ, so div u = 0 is built in. Taking the curl of the steady perturbation equation removes the pressure:

  ū·∇ω + u·∇ω̄ − νΔω = f,  ω̄ = ∂₁ū₂ − ∂₂ū₁ (the potential source is irrotational).

Split the operator as L₁ := ū₁∂₁ − νΔ (the 111 reference) plus the remainder R := ū₂∂₂ω + u·∇ω̄, where u = K_BS * ω and |K_BS(z)| = 1/(2π|z|). The domain is R₁ < |x| < X with ω = 0 on both circles. The inflow condition ω(R₁) = 0 replaces the core overlap, as in 111. The core coupling is not treated.

## 2. The norm and Lemma 114-R: the reference inverse is bounded, norm ≤ 1 [PROVED]

**Barrier.** Take Ψ = r^{-a}·exp(−s/(2νb)) with s = r − x₁. In the wake, s ≈ y²/(2x), so Ψ ≈ x^{-a}e^{-y²/(4νbx)}. This is a Gaussian of width √b times the wake width, with algebraic decay a.

**Norms.** ‖ω‖_X := sup |ω|/Ψ and ‖f‖_Y := sup |f|/(LΨ).

**Lemma 114-R.** Let L be ū₁∂₁ − νΔ, or the full ū·∇ − νΔ. If LΨ > 0 on the annulus, then ‖L⁻¹f‖_X ≤ ‖f‖_Y.

*Proof.* L is a scalar second-order operator with no zeroth-order term. For f with |f| ≤ M·LΨ, the functions MΨ ∓ ω satisfy L(MΨ ∓ ω) ≥ 0 inside and are ≥ 0 on the boundary circles, since ω = 0 there and Ψ > 0. The weak maximum principle gives |ω| ≤ MΨ. ∎

This holds for any drift, so ū₂∂₂ may be kept inside the reference at no cost. There is no k and no pressure in the argument.

**Condition LΨ > 0.** For ū = e₁ on the axis, r·LΨ/Ψ → 1/(2b) − a. The scan over the exterior uses the full ū (deficit + source), ū₂, and ν∂₁² (`min r*LPsi/Psi` line of each log):

| (a, b) | 1/(2b) − a | min r·LΨ/Ψ, R₁ = 30 / 100 / 1000 |
|---|---|---|
| (0, 1.5) | 0.333 | 0.333 / 0.333 / 0.330 |
| (0.1, 2) | 0.150 | 0.151 / 0.151 / 0.149 |
| (0.25, 1.5) | 0.083 | 0.086 / 0.085 / 0.081 |
| (0.25, 1) | 0.25 | **−1.24** (lateral, θ ≈ 0.95): b = 1 is the Oseen-critical width and is excluded |

The condition is an exact inequality, but here it is checked on a finite grid (40 radii × 460 angles, float). It is IND and not an arb certificate.

**Remark on the ū₁-only reference (the task's split).** With L₁, the term ū₂∂₂ω would have to be a bounded map X → Y. It is not, because X is a sup norm with no gradient control, and L₁⁻¹∂₂ has no comparison-principle bound. So in this framework ū₂∂₂ **must** go into the reference, and Lemma 114-R allows it. The remainder is then just u·∇ω̄.

## 3. The remainder as an operator norm [PROVED reduction; numbers IND]

We have |u(x)| ≤ ‖ω‖_X·U_Ψ(x), with U_Ψ(x) = (2π)⁻¹∫Ψ(y)/|x−y| dy. Hence

  ‖L⁻¹(u·∇ω̄)‖_X ≤ q := sup_x |∇ω̄(x)|·U_Ψ(x)/LΨ(x).

This is an operator norm in X, which is what NK needs. It is not a spectral radius.

Numbers from `wk0sf_barrier.py`, with U_Ψ truncated to x′ ∈ [R₁, 10R₁]. Since U_Ψ increases with X, these are **lower bounds** for this q. Sample points are at x ∈ {1.01, 2, 5}·R₁ and η ∈ {0, 0.7, 1.5}.

| R₁ | q, (a,b) = (0, 1.5) | q, (0.1, 2) | q, (0.25, 1.5) | min over sampled points | < 1? |
|---|---|---|---|---|---|
| 30 | **143** | 293 | 292 | 3.3 (η = 0.7, where ∂ω̄ has a zero) | **NO** |
| 100 | **159** | 352 | 409 | 2.6 | **NO** |
| 1000 | **189** | 449 | 626 | 2.1 | **NO** |

The maximum sits on the axis, where |∂₂ω̄| = d/(2νx) = A x^{-3/2}/(2ν). The earlier X = 100R₁ runs (killed by the time limit) had reached 173–712 at R₁ = 100 before stopping (the first run, `wk0sf_barrier_R100_a0.25_b1.0.json`, which used the excluded width b = 1), so the numbers grow with X, as §4 predicts.

## 4. Why it fails, and why no positive weight can fix it [PROVED]

**(i) Mass monotonicity ⇒ q = ∞.** Because div ū = 0, LΨ = div(ūΨ − ν∇Ψ). Integrate over the strip {x₁ = t} and let |y| → ∞ (Ψ decays like a Gaussian). This gives

  d/dt ∫(ū₁Ψ − ν∂₁Ψ)dy = ∫LΨ dy ≥ 0.

So the flux of *any* admissible barrier is nondecreasing. Then ∫Ψ dy ≥ c > 0 for all large x, and U_Ψ(x) ≥ (2π)⁻¹∫_{2x}^{X} c/x′ dx′ → ∞ (logarithmically). So q = +∞ in every positive-weight sup norm in which the reference inverse is comparison-bounded. This holds for any a and b, and also for the 111 L¹_x-type norms built on positive weights.

**(ii) The local part alone is O(10) and R₁-independent.** Even the near-field part of U_Ψ, from distances ≤ √(νx), is ~ Ψ·√(νx)·log/π. Combined with LΨ ≈ (1/(2b) − a)Ψ/x and |∇ω̄| ~ A x^{-3/2}/(2ν), this gives

  q_loc ~ (A/(2π√ν))·log(·)/(1/(2b) − a) ≈ 2·log/(1/(2b) − a) ≳ 6.

The wake is self-similar, so there is no x-decay. That is why R₁ = 1000 does no better than R₁ = 30. It is the vorticity-side face of 111's u₂∂₂ū₁ = 5.35/x term and of 110's invariant K₁₂K₂₁.

**(iii) What the true operator does.** The perturbation vorticity sourced by curl data carries zero net circulation per station, since ∫∂₁h₂ − ∂₂h₁ dy = ∂₁∫h₂. The dangerous u comes from the *signed* Biot–Savart integral of a wake-odd ω, which cancels to leading order. An absolute-value norm cannot see this.

## 5. Minimal missing input

The missing input is a norm on ω carrying a **moment/sign structure**. Concretely:
- ω = ∂₂χ + ∂₁ζ (divergence form) with weighted sup on (χ, ζ); equivalently, a weight on ψ in place of ω;
- together with a reference-inverse bound for L on divergence-form data. The comparison principle does not give this; it needs a gradient/Schauder-type barrier estimate for ū·∇ − νΔ with the Oseen-wake drift.

In such a norm the Biot–Savart factor becomes the bounded ∇^⊥Δ⁻¹∂ (a Calderón–Zygmund operator), and the self-similar O(10) coupling must then be measured again. Nothing in this doc shows that the resulting number is < 1.

## Status

| item | status | evidence |
|---|---|---|
| ψ/ω formulation, pressure-free, div u = 0 built in | CLOSED (exact) | §1 |
| Lemma 114-R: L⁻¹: Y → X norm ≤ 1 (comparison), any drift incl. ū₂∂₂ | PROVED, given LΨ > 0 | §2 |
| LΨ > 0 for (a,b) ∈ {(0,1.5), (0.1,2), (0.25,1.5)}, all R₁ | IND (grid scan, float) | logs, `min r*LPsi` |
| ū₂∂₂ω as a remainder under the ū₁-only reference | NOT BOUNDED in sup-weighted X; absorbed into the reference instead | §2 remark |
| ‖L⁻¹(u·∇ω̄)‖_X < 1 at R₁ = 30 / 100 / 1000 | **FAILS**: ≥ 143 / 159 / 189 (best weight, truncated lower bound) | §3, `wk0sf_barrier_R*.log` |
| no positive-weight norm works (flux monotonicity ⇒ q = ∞; local part R₁-independent) | PROVED | §4 |
| k = 0 exterior Neumann | **OPEN**. Missing input: a divergence-form/moment ω-norm plus a reference inverse on divergence data | §5 |

## Self-referee

1. **Majorant, not the true norm.** q bounds ‖L⁻¹M‖ from above. §4(i) shows this *majorant* is infinite, not that the operator is. It is the same caveat as in 110, now proved to be unavoidable for positive weights.
2. **Truncation.** The quoted q use X = 10R₁ and ≤ 6 sample points per run. They are lower bounds for the majorant, which only strengthens "fails". The X = 100R₁ runs did not finish within the sandbox time limit.
3. **Quadrature.** Nested adaptive `quad` handles the 1/|x−y| singularity through breakpoints. The lateral cutoff is 8σ and the upstream/lateral Ψ mass is dropped (it is exponentially small). None of this is certified.
4. **LΨ > 0** was checked on a finite grid with finite-difference derivatives. A rigorous version needs an interval evaluation of the closed-form LΨ, which is straightforward but not done.
5. **Inflow ω(R₁) = 0** replaces the core coupling (the referee's 111 objection still applies). The exterior Biot–Savart also omits u induced by core vorticity and by the harmonic part of ψ. Both only add to the remainder.
6. **Base flow ASSUMED** (Oseen wake, F = 1.362). q scales linearly in F, so passing would need F ≲ 1/140 of its value. The conclusion is insensitive to this.
7. **111's 0.013 is not contradicted.** It is a spectral radius of signed dynamics in a one-way model. This doc is an absolute-value operator norm, and the gap between them is exactly the sign cancellation of §4(iii).
