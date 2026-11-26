# 511 — Lowering Y below 5e-5: mechanism of the m-tail, why k = 0 alone fails, and the correction-field design

## 1. Kill: a k = 0-only M = 256 solve
Measured per-k m-tail (510 §5, R60_L3): k = 0 carries 1.3e-4, k = ±1..±10 together carry the rest, with rms total 1.68e-4.
- Removing k = 0 *completely* leaves √(1.68² − 1.3²)·1e-4 ≈ **1.06e-4 (rms)**, about 1.2e-4 in sup_t.
- That is a 1.5× gain, not the 2–3× claimed in 510. Against the ≤ 5e-5 target it is **insufficient alone. Killed** as a standalone lever.

## 2. Mechanism of the m-tail (pinned)
r_ω at |m| > 128 is the **product truncation**. gal's convective term Σ_j u_j·∇ω_{k−j}, formed from modes |m| ≤ 128, produces angular content up to 256
that the M = 128 test space cannot balance. Three consequences follow.
- **The tail is forcing, not error in the represented modes.** A correction field δ carried on 128 < |m| ≤ 256 solving the linearised equation
  L_{x̄} δ = −P_{(128,256]} N(x̄) absorbs it to first order. What is left is:
  - N(δ), which is quadratic and tiny;
  - the spill of δ × x̄ products to |m| > 256.
- **The spill is negligible if the true field has decayed by |m| = 256.** The wake half-width at r ≈ 50 is about √(νx) ≈ √(0.04 · 50) ≈ 1.4, which is
  about 0.028 rad in angle. A Gaussian profile then gives angular spectrum ~ e^{−(0.028 m)²/2}:
  - m = 128: e^{−6.4} ≈ 1.7e-3;
  - m = 256: e^{−25.7} ≈ 7e-12.

  So **M_eff = 256 should push the m-tail down by orders of magnitude**, not by a constant factor. (Check: sample W's vorticity on r = 50, where W has wake-coordinate
  resolution, FFT it, and confirm the decay rate. This is the next measurement; it is cheap.)
- **Every k matters, not just the mean.** Products u_j ω_{k−j} distribute over all k ≤ K. So δ must cover all 2K + 1 harmonics.

## 3. Design: a one-shot correction field, no change to gal
The NK approximate solution may be any function, so take x̄_new = x̄_gal + δ, with δ stored separately and yest evaluating the residual of the sum.

| item | content |
|---|---|
| support | r ∈ [40, 60] (where 1.9e-4 of the 2.0e-4 lives), 128 < \|m\| ≤ 256, \|k\| ≤ 10 |
| operator | linearised vorticity equation about x̄. At high m, ν m²/r² ~ 0.6 and advection i m u_θ/r ~ 3–6 dominate. Coupling in m comes through the wake's own spectrum (bandwidth ~60). Coupling in k comes through U_{k≠0}, about 0.1–0.3 of U₀ in the wake |
| solve | block Jacobi in k (the k-diagonal block uses the time-mean U₀); each block is about 256 m × 50 radial ≈ 1.3e4 unknowns, banded in m. Then sparse LU per k, iterated over the U_{k≠0} coupling. It converges if that coupling is < 1 in the block norm, and 0.1–0.3 suggests 3–5 sweeps |
| BCs | δ = 0, δ_r = 0 at r = 40 (inner region well resolved). At r = 60 δ must be consistent with W. W is wake-resolved, so the closure trace is unchanged to the m > 128 level. Set δ's trace to the W trace's m > 128 part |
| cost | 21 blocks × (LU of about 1.3e4, bandwidth ~60·NR) per sweep. Minutes, with no 3.5 h coupled PC |
| expected | the m-tail falls from 1.7e-4 to the spill level. If the decay check holds, Y is then set by the k-tail and radial pieces, about 2e-5, **below the 5e-5 target** |

## 4. Risks
- The δ × x̄ k-coupling may need many sweeps if U_{k≠0}/U₀ approaches 1 near x ≈ 40.
- δ changes the interface data at r = 60. It must be included in the next W coupling pass, otherwise Ω drifts again (509g).
- The decay estimate assumes a Gaussian wake profile at r ≈ 50. The street's vortex cores (size ~1) are narrower in angle than the mean wake
  (1/50 rad ≈ 0.02), so the decay may be slower, about e^{−(0.02 m)²/2}. That is still e^{−13} at m = 256, so the conclusion survives.

## 5. Decay check (W's own spectrum, through the ML = 256 lift)
max_k (m/r)²|ψ̂_{k,m}| from lift60_w (W-derived, ML = 256):

| r | m = 64 | 96 | 128 | 160 | 192 | 224 | 256 |
|---|---|---|---|---|---|---|---|
| 45 | 6.7e-6 | 2.6e-6 | 4.3e-7 | 2.3e-7 | 6.4e-8 | 3.0e-8 | 2.5e-8 |
| 50 | 3.0e-5 | 1.5e-5 | 3.5e-6 | 7.8e-7 | 7.2e-7 | 3.0e-7 | 1.1e-7 |
| 58 | 2.5e-5 | 8.5e-6 | 5.1e-6 | 1.6e-6 | 4.7e-7 | 2.3e-7 | 1.4e-7 |

**The §2 Gaussian estimate is wrong.** The decay is roughly exponential, e^{−m/37}, from m = 128 to m = 256 it drops by a factor of 17–35, not 1e9.
Part of this may be the lift's σ/χ windows, which have finite smoothness and give algebraic tails. Either way, the content above 256 is about 1/20–1/35 of
the content above 128.

**Revised expectation for the δ correction.** The m-tail goes from 1.7e-4 to about **5e-6–1e-5**, and Y is then about 2–3e-5. That is **still below the 5e-5
target**, but with a margin of about 2×, not orders of magnitude. The design in §3 stands.
