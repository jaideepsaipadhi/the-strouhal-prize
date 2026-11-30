# 634 — Lemma P (633) is FALSE for arbitrary delays: fast adversarial modulation produces parametric resonance in the deep tail, with ratios up to 3.6. It holds, with max ratio ≤ 1.014, for delays slow compared with the wave period. The physical delay is slow; its resonant spectral content is ~1e-3. The lemma is restated with a rate condition.

## Stress test (adv.py; x₀ = 2600, d = 0.0386, (1 − d)⁻¹ = 1.040)
Max over 150 random band-limited delays δ(t) ∈ [0, d] with correlation time τ, plus 100 bang-bang square waves of random period (5–60) and phase:

| k | L | \|G_free\| | τ = 1000 | 200 | 50 | 20 | bang-bang |
|---|---|---|---|---|---|---|---|
| 1 | 50 | 0.745 | 1.003 | 1.011 | 1.013 | 1.014 | 1.011 |
| 1 | 100 | 0.556 | 1.000 | 1.000 | 0.999 | 0.998 | 0.991 |
| 1 | 170 | 0.369 | 1.000 | 1.000 | 0.998 | 0.994 | 0.982 |
| 1 | 300 | 0.172 | 1.000 | 1.000 | 0.997 | 0.999 | 0.969 |
| 2 | 50 | 0.310 | 1.000 | 1.000 | 1.000 | 0.997 | 0.982 |
| 2 | 170 | 0.019 | 1.000 | 1.000 | 0.990 | 1.028 | 1.040 |
| 2 | 300 | 9e-4 | 1.000 | 0.999 | **1.48** | **2.68** | **3.65** |

- **Slow delays (τ ≥ 200):** max ratio 1.011, inside (1 − d)⁻¹.
- **Fast delays near the wave period:** in the deep tail, where |G_free| is ~1e-3 of its peak, the ratio can exceed 1 by a lot. The delay re-phases the oscillation coherently.
- Those excursions occur where |G_free| is ≲ 1e-3 of its peak, so their contribution to an operator norm (L¹ of the kernel ≈ 1/ε) is negligible in absolute terms. But **Lemma P is false as a pointwise ratio statement**, and it must not be used in that form.

## The physical delay is slow
δ(t) = d·G(Y_t/b(X_t)), with Y a Brownian motion. Its fluctuation spectrum near frequency ω behaves like (d/b)²(2ν)/ω². At the resonance ω = kΩ ≈ 0.38k and x = 2600 (b ≈ 20, d ≈ 0.039), the resonant amplitude is ~(d/b)√(2ν)/(kΩ) ≈ 1.4e-3/k. That is far below what parametric resonance needs: the τ = 20–50 runs used O(d) modulation, about 30× larger.

## Lemma P′ (restated, to prove)
For δ ∈ [0, d] whose Fourier content at frequencies |ω| ≥ ω₀ (ω₀ ≪ kΩ) has amplitude ≤ ρ, the conditional kernel satisfies |G_δ(x)| ≤ (1 − d)⁻¹|G_free(x)| + C·ρ·kΩ·(1/ε_k)·|G_free|_{L¹}.

For the operator-norm statement this suffices: the second term contributes O(ρ·kΩ/ε_k) relatively, which is (1.4e-3/k)·(0.38k)·170 ≈ 0.09. That is small, but not negligible. It needs a tighter estimate of the Brownian δ spectrum, or an operator-norm argument in place of the pointwise one.

## Honest status of the tail
The leading mechanism is confirmed (slow delays only help, up to the 1.04 Jacobian). A rigorous tail lemma has to:
- (i) handle the small high-frequency part of δ, a ~9% relative term that needs a sharper bound;
- (ii) be stated in operator norm, not pointwise.
