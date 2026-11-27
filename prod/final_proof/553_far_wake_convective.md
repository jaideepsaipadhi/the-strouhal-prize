# 553 — Lemma F is false in unweighted L². The far steady wake is convectively unstable at a constant wake Reynolds number of ≈ 20, with integrated amplification ∝ x^{0.48}. The NK must be posed in a downstream-decaying weighted norm.

## Far-wake similarity (Oseen wake behind the cylinder)
- U = 1 − d·e^{−y²/b²}, with b = √(4νx) = 0.4√x and momentum thickness θ = C_d·D/2 = 1.405 (gal's C_d, radius units).
- So d = θ/(√π b) = 1.97/√x and **Re_w = d·b/ν = θ/(√π ν) = 19.7, independent of x.** At x = 600: d = 0.08, b = 9.8.

## Local temporal stability (Orr–Sommerfeld, Gaussian wake, `os.py`; Chebyshev with an algebraic map, crude clamped ends)
| Re_w | 5 | 10 | **20** | 40 |
|---|---|---|---|---|
| max_α α·c_i (units d/b) | 0.003 | 0.045 | **0.097** | 0.136 |

**Re_w ≈ 20 is well above the temporal threshold (≈ 5).** The far wake is convectively unstable everywhere downstream. This is consistent with the
known secondary far-wake instability of cylinder wakes.

## Integrated amplification along the wake
The local growth rate is σ = 0.097·(d/b) = 0.097·4.9/x ≈ 0.48/x. A packet riding at U ≈ 1 gains
  exp(∫σ dx) = (x₂/x₁)^{0.48}, **unbounded as x₂ → ∞.**
- The most unstable wavelength scales with b ∝ √x, so a fixed packet cannot stay at peak growth. The algebraic exponent is therefore an upper
  estimate, but it is not zero.
- **Consequence:** in unweighted L² of the exterior, the linearized period map has unbounded transient amplification along the wake.
  (I − M)⁻¹ is not bounded. Equivalently, the essential spectrum lies in the unstable region. **Lemma F (550/552), as stated, is false.**
- In a truncated domain (the gal disc, or W to x = 2000) this shows up as a finite but large amplification that grows with the domain:
  (2000/600)^{0.48} ≈ 1.8 beyond x = 600, and (2000/50)^{0.48} ≈ 5.9 from the near wake.

## The fix: weighted norm downstream (standard for convective instability)
- With w = (1 + x₊)^{−2α}, the weighted energy identity gains −½∫(U·∇w)|v|² = +α(U/(1 + x))·w|v|² of damping.
- **Modal criterion:** α > 0.48. The polynomial weight beats the algebraic growth.
- **Energy-method criterion (rigorous, crude):** the mean-wake strain is |∇U| ≈ d/b·√2e^{−1/2} ≈ 2.9/x, so α > 2.9. That is about 6× the modal
  value, the usual energy-vs-modal gap.
- **Cost on the other NK constants:**
  - Y₀ and b improve: the downstream response is down-weighted.
  - Z₂ gets worse: the bilinear term is not bounded on a weighted L² space with w → 0, since weighted-L² functions can be large far away.
    **The standard repair is a mixed norm:** unweighted near the body, weighted L² plus weighted L^∞ (or H² via Agmon) in the far wake,
    so that the products B(u, v) are controlled pointwise.
  - 513 found exponential weights unfavourable for Z₂. A polynomial weight with α ≈ 0.5–3 costs only (1 + x)^{α} at the far end of where the
    correction δ lives, and δ decays there.

## Consequences for the plan (552)
1. The certificate norm becomes a **mixed weighted norm**. Y₀, b, Z₁ and Z₂ must be re-derived in it. The near-body work (b dominated by the Hopf
   amplitude mode, Lemmas A/B, the band) is unchanged.
2. The far-wake band (48 < x ≲ 600) remains. Beyond x ≈ 600, Lemma F holds **in the weighted norm** with α > 2.9 (energy) and no computation.
3. Next on paper: Z₂ in the mixed norm, using Agmon/Ladyzhenskaya with the weight, plus the decay of the true correction δ in the far wake
   (the δ-equation is linear-dominated there).
