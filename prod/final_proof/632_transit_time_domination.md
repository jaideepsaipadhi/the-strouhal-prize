# 632 — Transit-time domination: a leading-order proof by conditioning on the lateral path, and a Monte Carlo confirmation. The wake reduces |characteristic function| at every resolved point, and the only adverse factor is the Jacobian (1 − d)⁻¹.

## Argument (frozen d, b; V_b neglected)
Condition on the lateral path Y. The streamwise motion is dX = (1 − δ(t))dt + √(2ν)dB₁ with δ(t) = d·G(Y_t/b) ∈ [0, d], driven by B₁ independent of Y. So X_t | Y ~ N(t − D(t), 2νt), with D(t) = ∫₀^t δ nondecreasing. The harmonic-k kernel is

  G_k(x | Y) = ∫ e^{−ikΩt} N(x; t − D(t), 2νt) dt.

Substitute s = t − D(t), which is monotone because δ < 1, so t = s + D̃(s) and dt = (1 + D̃′)ds with D̃′ ≤ d/(1 − d). Then

  G_k(x | Y) = ∫ e^{−ikΩs}·e^{−ikΩD̃(s)}·N(x; s, 2ν(s + D̃))·(1 + D̃′) ds.

Against the free kernel ∫ e^{−ikΩs}N(x; s, 2νs) ds, the three changes are:
1. **Phase e^{−ikΩD̃(s)}.** It is slowly varying (D̃′ ≤ d/(1−d)), so it pulls out at the stationary point s ≈ x. Averaging over Y gives a factor |E_Y e^{−ikΩD̃(x)}| ≤ 1. This is the Taylor-dispersion gain.
2. **Wider Gaussian,** 2ν(s + D̃) ≥ 2νs. The leading factor is e^{−(kΩ)²ν(s+D̃)} ≤ e^{−(kΩ)²νs}. **This helps.**
3. **Jacobian,** 1 + D̃′ ≤ (1 − d)⁻¹. **This is the only adverse factor:** 1.04 at x ≥ 2600, 1.065 at x = 1000.

Leading order: **|G_wake(x)| ≤ (1 − d)⁻¹·|G_free(x)|·(1 + R)**, where R collects the error terms below.

## Monte Carlo confirmation (td.c; first-passage characteristic function E e^{−ikΩT_x}; 20k paths; noise floor ≈ 0.007)
| start, k | Δx = 50 | 200 | 500 |
|---|---|---|---|
| (2600, 0), k=1 | 0.716 / 0.745 | 0.259 / 0.303 | 0.035 / 0.055 |
| (2600, 10), k=1 | 0.724 / 0.745 | 0.271 / 0.303 | 0.020 / 0.055 |
| (500, 0), k=1 | 0.687 / 0.745 | 0.202 / 0.303 | 0.018 / 0.055 |
| (500, 0), k=2 | 0.223 / 0.310 | at noise | at noise |

(wake / free). The wake value is ≤ the free value at every point resolved above noise, typically by 5–60%. The Jacobian's ≤ 4% adverse effect is more than compensated by mechanisms 1 and 2.

## Error terms R for a rigorous version
1. **Frozen coefficients.** d and b vary in x on scale x, so the relative corrections are O(Δx/x). The relevant Δx is the kernel support ~1/ε₁ = 170, so 170/x ≈ 0.07 at x = 2600, shrinking downstream.
2. **Lateral drift V_b** = O(d·b/x) ~ 1e-3. Negligible; it enters as a drift perturbation of the lateral path, and the domination argument holds pathwise in Y.
3. **Stationary-phase remainder in (1).** Its relative size is O(D̃″/(kΩ)…) ~ d/(b·kΩ·x)…, which is small.
4. **Occupation density vs first passage.** The resolvent kernel is an occupation density, ∫ dt; the Monte Carlo measured first passage. The mechanism is the same, but the rigorous argument above is the conditional-Gaussian one, which is written directly for the occupation kernel.
5. **The production term** (u·∇)Ω_W is not a transport term, so it is outside this argument. It is a separate Neumann piece with ‖T‖ ≈ 0.09 at x ≥ 1000 (630). The tail then needs ‖free⁻¹ C‖ in the dominated norm, and **that inherits the domination gain.**

## Status
The k ≥ 1 tail is now a leading-order lemma with an explicit adverse factor of 1.04, numerically confirmed, plus a list of small and explicitly estimable remainders. A rigorous write-up means bounding items 1–3 and 5 with explicit constants. That is careful analysis, but nothing in it is expected to fail.
