# 635 — The Y-averaged kernel (the one the operator uses) is dominated: max |E_Y G|/|G_free| = 1.0016 at the tail start, against the allowance (1 − d)⁻¹ = 1.040. High-frequency parts of the delay enter only at second order, by Gaussian independence. Lemma P″ replaces the false pointwise Lemma P.

## Averaged kernels with the physical Brownian delay (hf.py; 300 lateral paths; raw δ vs δ low-pass filtered at time scale 200)
| x₀ | k | L = 50 | 170 | 300 | HF effect \|raw − slow\|/\|G_f\| |
|---|---|---|---|---|---|
| 2600 | 1 | **1.0016** | 0.915 | 0.814 | 0.9–3.3% |
| 2600 | 2 | 0.902 | 0.634 | 0.401 | 1.7–4.1% |
| 500 | 1 | 0.947 | 0.484 | 0.251 | 4–14% |
| 500 | 2 | 0.659 | 0.111 | 0.057 | 3–8% |

- Every averaged ratio is ≤ 1.0016.
- The deep-tail parametric resonance of 634 does not occur for the averaged kernel with physical delays.
- The HF effect partly reflects Monte Carlo noise (the same paths are used for both, so it is correlated, but the sample is finite). It is largest at x₀ = 500, where d is larger, and stays a few percent at the tail start.

## Lemma P″ (averaged domination; proof structure)
1. **Splitting.** Let Y = Y_s + Y_h, the outputs of complementary linear filters, low-pass and high-pass at cut-off ω₀ ≪ kΩ. For Gaussian Y with orthogonal filter bands, **Y_s and Y_h are independent** Gaussian processes.
2. **Expansion.** Write δ = d·G(Y/b) = δ(Y_s) + δ′(Y_s)Y_h + R₂, with |R₂| ≤ ½ sup|δ″|·Y_h².
3. **Kernel expansion.** G(x | Y) = G(x | Y_s) + L[Y_s](Y_h) + O(‖Y_h‖²), with L linear in Y_h. By independence and E Y_h = 0, **E[L[Y_s](Y_h) | Y_s] = 0**, so the first-order HF term vanishes exactly after averaging.
4. **Slow part.** G(x | Y_s) has a slow delay, and it is dominated with allowance (1 − d)⁻¹ by the constant-delay closed form (633) together with the slow-delay stress test (634: ≤ 1.014). A rigorous proof of the slow case is still needed; it is a perturbation of the constant case by δ_s′ ≲ d·ω₀.
5. **Second-order remainder.** O(E‖Y_h‖²·(d/b²)·(kΩ/ε_k)…), from the HF spectral variance (d/b)²(2ν)/ω₀ and similar terms. At the tail start this is small, consistent with the measured ≤ 4%.

Steps 1–3 are exact. Steps 4–5 need explicit constants, and their size is now known from measurement.

## Tail assembled (conditional on writing out 4–5)
‖𝓛_k⁻¹‖_{x≥2600} ≤ 1.04·(1 + O(0.04))·‖𝓛_{k,free}⁻¹‖, where Lemma R bounds the free part: about 177–185 for k = 1. Combined with the certified strip (≤ 156.5 to x = 2600), the full k = 1 far field is ≲ 185, or ≈ 11 per period.
