# 633 — Domination holds PATHWISE, conditionally on each lateral path: the conditional kernel ratio |G(x|Y)|/|G_free| ≤ 0.97 for k=1 in every tested case. The 632 stationary-phase formula is inaccurate (errors 7–68%) and is dropped. The lemma to prove is a deterministic inequality for Gaussian oscillatory integrals with a monotone delay.

## Exact conditional kernels (spr.py; 200 lateral paths per case; exact quadrature of ∫e^{−ikΩt}N(x; t − D(t), 2νt)dt)
| k | x₀ | L = x − x₀ | median ratio | **max ratio** | stationary-phase error |
|---|---|---|---|---|---|
| 1 | 500 | 100 | 0.927 | 0.967 | 15% |
| 1 | 500 | 170 | 0.846 | 0.930 | 23% |
| 1 | 500 | 400 | 0.669 | 0.886 | 39% |
| 1 | 2600 | 100 | 0.968 | **0.973** | 7% |
| 1 | 2600 | 170 | 0.922 | 0.948 | 12% |
| 1 | 2600 | 400 | 0.797 | 0.869 | 24% |
| 2 | 500 | 100 | 0.593 | 0.815 | 49% |
| 2 | 2600 | 100 | 0.786 | 0.834 | 25% |
| 2 | 2600 | 170 | 0.649 | 0.723 | 39% |

At k=2, L = 400 the max ratios (2.2, 0.97) occur where |G_free| ≈ e^{−ε₂·400} ≈ 1e-4, inside quadrature noise, so they are not meaningful.

**No averaging over Y is needed.** For every individual lateral path the wake reduces the kernel. This is stronger, and cleaner to prove, than 632's averaged statement.

## Constant-delay closed form (the model case)
For δ(t) ≡ δ, the conditional kernel is exactly free Oseen at speed 1 − δ:
  |G_δ(x)|/|G_free(x)| ≈ (1 − δ)⁻¹·exp(−ν(kΩ)²x[(1 − δ)⁻³ − 1]) ≤ (1 − δ)⁻¹.
The ratio drops below 1 once 3δ·ε_k·x ≳ δ, i.e. within about one decay length 1/(3ε_k) of the source. The adverse factor (1 − δ)⁻¹ ≤ (1 − d)⁻¹ appears only near the source, where the kernel is O(1) and not oscillation-limited.

## Lemma P (to prove)
For any measurable δ: [0, ∞) → [0, d] with d < 1, and D(t) = ∫₀^t δ,

  |∫₀^∞ e^{−ikΩt} N(x; t − D(t), 2νt) dt| ≤ (1 − d)⁻¹·sup_{δ'∈[0,d]} |G_{δ'}(x)| ≤ (1 − d)⁻¹·|G_free(x)|·max(1, …).

Approach: the kernel is a Laplace-type transform in the delay. Show that its modulus is maximized by constant delays, the extreme points of the convex set of admissible D. The modulus of a linear functional of D·e^{…} is not convex, so this needs an argument. One option is a comparison principle for the PDE ∂_t p = ν∂_x²p − (1 − δ(t))∂_x p with time-dependent drift, written in the moving frame.

## Assembled tail statement (once Lemma P holds)
For x ≥ X = 2600:
- ‖𝓛_k⁻¹‖_{tail} ≤ (1 − d(X))⁻¹·‖𝓛_{k,free}⁻¹‖·(1 + O(production)), with (1 − d)⁻¹ = 1.04 and Lemma R bounding the free part;
- production ‖T‖ ≈ 0.09 inherits the same domination.

This joins the certified strip at X with a Lemma R tail at ≤ 1.04 × 170 ≈ 177 for k=1.
