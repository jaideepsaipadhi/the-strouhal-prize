# 620 — Item 6 (unbounded exterior): an exact weighted Oseen contraction that matches the measured tails, a wake-production threshold R₀(η), and the remaining obstruction (weighted Biot–Savart/pressure). Note: 603/604 re-derived 553/556 (far-wake OS, gain ≈ 3.7, band exit x ≈ 95/k²); 556/558 stand.

## Lemma O (free Oseen, exponential weight) — exact
For u_t + U u_x = νΔu on ℝ², set v = e^{−ηx}u. Then v_t = −U(v_x + ηv) + ν(Δv + 2ηv_x + η²v), and the v_x terms are skew, so

  ½ d/dt‖v‖² = −η(U − νη)‖v‖² − ν‖∇v‖².

Hence ‖e^{−ηx}e^{tL_O}e^{ηx}‖_{L²→L²} ≤ e^{−η(U−νη)t}, **uniformly in the harmonic k, including k = 0.** The weight removes the Oseen zero spectrum (the Stokes/Oseen-paradox direction) that makes the unweighted period map have I − M non-invertible (592).

Unweighted, the worst free mode for harmonic k is the long-wave train at streamwise wavenumber kΩ/U, damped only by ν(kΩ/U)²:
- k=1: 0.908 per period;
- k=2: 0.680 per period;
- k=0: the multiplier approaches 1.

## Check against the measured complement tails (612/613)
| norm | Lemma O prediction (per period) | measured tail |
|---|---|---|
| unweighted (k=1 long wave) | 0.908 | 0.92–0.93 |
| η = 0.01 | 0.849 | 0.80–0.82 |
| η = 0.02 | 0.721 | 0.70–0.72 |

**The slow continuum in the complement is exactly the free Oseen long-wave spectrum,** so its rate is known in closed form. The free-exterior contribution to b at η=0.02 is 1/(1 − 0.721) ≈ 3.6.

## Adding the wake (linearization about W = ū − U)
Vorticity form, weight p = e^{−ηx}:
  ω_t + U ω_x + (W·∇)ω + (u·∇)Ω_W = νΔω.
- **(W·∇)ω.** This is skew up to the weight term ½∫(W·∇p²)ω² = −η∫W₁p²ω². In the wake W₁ ≥ −d, so this costs at most ηd‖pω‖², which shifts U → U − d. That is mild.
- **(u·∇)Ω_W (production).** Here |∇Ω_W| ~ d/b² ≈ 12.3·x^{−3/2} for the mean similarity wake; in velocity form the corresponding term is |∇W| ≤ 4.23/x (553/605 numbers). The street's k ≠ 0 part decays beyond x ≈ 72/k² (604) and is added explicitly.
- **Contraction threshold:** with production ≤ 4.23/x, the far field x ≥ R₀ contracts in the weighted norm when η(U − νη) > 4.23/R₀, i.e.
  - η = 0.01: R₀ ≈ 423;
  - **η = 0.02: R₀ ≈ 212;**
  - η = 0.03: R₀ ≈ 141.
- Inside R₀ the dynamics belong to the computed block, which is the disc plus the wake strip (562: the band to R₀ ≈ 100–200 was already planned).

## The obstruction: weighted induction
The production term needs u (or the pressure, in velocity form) in the same weight. With p = e^{−ηx}, induction from vorticity **downstream** of the evaluation point carries the weight ratio e^{+η(y₁−x₁)} against a Biot–Savart kernel decaying only like 1/|x−y|. So **‖p u‖ is not bounded by ‖p ω‖** with a pure exponential weight, and the same holds for the pressure Riesz transform. This is exactly 555's obstruction in a cleaner form.

Proposed way out, to be proved:
- **Mixed norm.** Use ‖ω‖ = max(‖pω‖_{L²}, κ‖ω‖_{L¹}). The L¹ norm of vorticity does not grow under advection-diffusion by a divergence-free field. Its only source is (u·∇)Ω_W, bounded by ‖u‖_∞‖∇Ω_W‖_{L¹(x≥R₀)}, and the wake factor is integrable: ∫ d/b² · b dx ~ ∫ x^{−1}… that is a log, so **it needs checking**. The street part is fine.
- **Split Biot–Savart.** In the production term, use the weighted L² bound for the near part (|x−y| < L, which costs e^{ηL}) and the L¹ bound for the far part (kernel ≤ 1/L). The production integrand is localized where ∇Ω_W lives (|y| ≲ 3b).
- **Open checks:**
  - (i) whether the L¹ source is summable along the wake or only log-divergent; a log could be beaten by the x^{−3/2} decay of ∇Ω_W against the 1/L far kernel;
  - (ii) whether Z₂ (the bilinear term) is controlled in the mixed norm — the L¹ part supplies the unweighted control that 555 lacked.

## Status
Item 6 is now reduced to one explicit linear lemma (Lemma O, exact), a wake-production threshold with explicit constants, and one analytic question: is the vorticity L¹ source along a Gaussian wake summable? That decides whether a mixed L¹/weighted-L² norm closes both the far-field contraction and Z₂.

## Check (i) done: the L¹ source along the wake is log-divergent
∫|∂_yΩ_W| dy = (d/b)·∫|(e^{−z²})″| dz = 3.431·d/b = **16.9/x** per unit streamwise length. The L¹ source rate is therefore ≤ ‖u‖_{L∞(wake)}·16.9·ln(X/R₀). That is unbounded as X → ∞ (17 at X=200 from R₀=72, 45 at X=1000, 83 at X=10⁴).

So a mixed norm with **unweighted L∞ control of u** does not close on its own. It needs the perturbation velocity to **decay** along the wake, at least like (ln x)^{−1−ε}, or better x^{−ε}. In the true problem the time-periodic Oseen wake perturbation does decay (its k ≠ 0 parts beyond the band, its k = 0 part like x^{−1/2}), so the right space is the **anisotropic Oseen-decay space** of Galdi/Farwig type, made quantitative:
- u ≲ x^{−1/2} inside the wake parabola;
- u ≲ |x|^{−1} outside it.

Then the source sum is ∫ x^{−1/2}·16.9/x dx < ∞, which is ≈ 2·16.9/√R₀ = 2.4 at R₀ = 200.

## Revised item-6 plan
The norm is weighted L² (η ≈ 0.02) for the linear contraction (Lemma O), intersected with an Oseen-decay sup norm (x^{1/2}|u| in the wake, |x||u| outside) for the induction and production terms and for Z₂.

What is needed:
1. **The free Oseen period map is bounded in the decay norm.** This follows from the explicit Oseen fundamental solution; it is classical (Oseen 1910 kernel bounds, Galdi's book), so constants can be computed.
2. **Production ≤ 2.4·sup(x^{1/2}|u|)** in L¹ of vorticity (computed above).
3. **The weighted-L² and decay norms close together.**

That is the concrete analytic programme for the unbounded domain. It is now stated with explicit numbers, and no step is known to fail.
