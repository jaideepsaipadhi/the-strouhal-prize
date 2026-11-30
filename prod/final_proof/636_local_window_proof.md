# 636 — Steps 4–5 of Lemma P″ via the local window: the kernel at x sees δ only within a t-window of width σ_t ≈ 3.7. This gives domination with allowance (1 − d)⁻¹(1 + 0.023), and the HF part at ~4e-6. The k ≥ 1 tail closes up to explicit write-up of the constants.

## Local window
In G_δ(x) = ∫ e^{−ikΩt} N(x; t − D(t), 2νt) dt, the Gaussian factor restricts t to a window around t*, defined by t* − D(t*) = x, of width σ_t = √(2νt*)/(1 − δ*). With ν = 0.04 and t* ≈ 170, σ_t ≈ 3.7. Contributions from |t − t*| > Kσ_t are ≤ e^{−K²/2}, absolutely.

## Step 4 (slow δ): explicit
- Inside the window, D(t) = D(t*) + δ*(t − t*) + ½δ′(ξ)(t − t*)².
- **Linear part, exact Gaussian integral:** |G| = (1 − δ*)⁻¹·exp(−(kΩ)²ν t*/(1 − δ*)²)·(1 + O(σ_t/t*)).
- Since t* ≥ x and (1 − δ*)⁻² ≥ 1, this is ≤ (1 − δ*)⁻¹·|G_free(x)|. The extra delay and extra spread both reduce |G|; only the Jacobian is adverse.
- **Quadratic part:** phase error ≤ kΩ·½·|δ′|_∞·σ_t². The physical slow delay has |δ′| ≲ d·ω₀ = 0.039 × 0.031 ≈ 1.2e-3, so the error is ≈ 0.383 × 1.2e-3 × 6.8 ≈ **3e-3**.
- **Frozen variance:** relative error ≈ σ_t/t* ≈ **0.02**.
- **Result:** |G_δ(x)| ≤ (1 − d)⁻¹·|G_free(x)|·(1.023) + (absolute tail ≤ e^{−K²/2}·peak).

## Step 5 (high-frequency part)
- High-pass Brownian motion above ω₀: Var Y_h ≈ 2ν/(πω₀) ≈ 0.8.
- Phase effect inside the window: kΩ·(d/b)·max|G′|·|Y_h|·σ_t ≈ 0.383 × (0.039/20) × 0.86 × 0.9 × 3.7 ≈ 2e-3.
- After averaging, the first order vanishes (635, Gaussian independence), so the effect is second order, ≈ **4e-6**.
- **635's measured 1–4% "HF effect" was mostly Monte Carlo noise** (300 paths).

## Consistency with 634 (fast adversarial delays)
The window argument controls relative error only where the window integral dominates. In the deep tail, |G_free| is exponentially small and the out-of-window contributions are not relatively small, so 634's large ratios are genuine. They are, however, **absolute** errors of size ≲ 1e-3 × peak. The tail lemma is an operator-norm (L¹/W-weighted) statement, so only absolute control matters, and the deep tail contributes negligibly to ∫|G|.

## Tail lemma (k ≥ 1, x ≥ 2600), assembled
‖𝓛_k⁻¹‖_tail ≤ (1 − d)⁻¹ × 1.023 × ‖𝓛_{k,free}⁻¹‖ + (absolute window-tail and production terms), with (1 − d)⁻¹ = 1.040 and Lemma R bounding the free part (≈ 170.4 for k=1). So ≈ 181 + small, for k = 1.

Production (u·∇)Ω_W: Neumann, ‖T‖ ≈ 0.09 at x ≥ 1000, with the same domination. Its explicit rigorous bound is via HLS (629) times this tail inverse, small because |∇Ω_W| ~ x^{−3/2}.

## What's left to write rigorously for the k ≥ 1 tail
- Explicit constants for the frozen-variance and window-tail terms (standard Gaussian estimates).
- The production-term bound.
- Lifting from the single-particle kernel (a scalar transport-diffusion, here 2D with lateral Y) to the W-weighted operator norm: integrate the pointwise kernel bound against W(x)/W(y). The free version of that integral is exactly 621's C_k^W computation.

No new idea is needed for any of these; each is a direct estimate.
