# 556 — Retraction of 553/555: the far-wake amplification is bounded (≈ 3.7), not ∝ x^{0.48}. The weighted-norm detour is unnecessary, and the existing A2 far-wake lemma (OU marching) is the right tool.

## The error in 553
553 integrated the **maximum** local growth rate σ_max = 0.097·d/b ≈ 0.48/x along the wake, which gives a log divergence. But a packet has a
fixed physical wavenumber α (it is advected nearly rigidly at U ≈ 1, and its wavenumber is conserved by the slowly varying parallel flow, as in WKB).
Its dimensionless wavenumber s = α·b(x) = 0.4α√x **sweeps through the unstable band** (0, s_max) and exits it, here at s_max ≈ 1.28 for Re_w = 19.7.

## Corrected integrated gain (WKB/parallel-flow estimate)
  ∫σ dx = ∫(d/b)·g(αb)dx, with (d/b)·x = 4.9, so this equals 4.9·∫g(s)·(2ds/s) = 9.8∫₀^{s_max} g(s)/s ds.
It is **independent of α** and finite. Computed from the Orr–Sommerfeld growth curve at Re_w = 19.7 (os.py): ∫g(s)/s ds = 0.132, exponent 1.30,
**amplification ≈ 3.7 for every packet.**
- Time-periodic view: physical frequencies are kΩ. The k ≥ 1 harmonics leave the unstable band at b ≈ 1.28/(0.383k)·…, i.e. x ≲ 95/k².
  Beyond that they are stable. k = 0 is steady and is the A2 marching problem.

## Consequences
- **553's "(I − M)⁻¹ unbounded in L²" and the need for a decaying weight are retracted.** 554's mixed norm and 555's "genuine analytic gap" are
  retracted with them, as are the β ≥ 1 decaying-δ requirement and the "prize wording" question. The literature remark (2D time-periodic theory
  is small-data or 3D) still stands, but it is not needed here.
- The far wake beyond the band contributes a bounded factor, about 3.7 (WKB), to b. That is comparable to the measured in-domain transient (≈ 2).
- **The rigorous route already exists in the repo:** prod/A2_FARWAKE.md proves a far-wake inverse for the *steady* (k = 0) parabolic linearization
  by marching in τ = ln x. The principal part is the Ornstein–Uhlenbeck operator, and the deficit coupling decays like x^{−1/2}, giving amplification
  exp(A·c_M·4.69/√R₀) with no smallness assumption. **Causality, not contraction.**
  - The time-periodic version, per harmonic k: ∂_t → ikΩ, which becomes ikΩ·e^{τ} in τ-variables. This is a rapidly growing imaginary shift, and
    it adds phase-mixing on top of the OU gap. It should make the k ≥ 1 estimates easier than k = 0, consistent with the band exit at x ≈ 95/k².
  - What A2 does not cover: the elliptic and pressure corrections and the matching. A2 lists them as subcritical (relative O(x^{−1/2})).

## Revised far-field plan
1. **Lemma F′ (time-periodic A2):** for each harmonic k, the OU marching estimate with the ikΩe^{τ} term, using the same Duhamel plus Gronwall
   kernel as A2. Starting point R₀ ≈ 100–200 (A2's recommendation). Inside R₀ the wake is in the computed band.
2. **Band:** x ≤ R₀ ≈ 100–200 instead of 600. That cuts 552's extra wake columns by about 3×: the strip area to x = 150 is ≈ 1.5e3,
   so ≈ 500 extra columns. **Total band ≈ 2e3.**
3. Lemma T (near-body truncation, 552) is still needed. The W linear stepper is still needed for the wake-strip columns between r = 48 and R₀.
