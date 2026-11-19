# 418 — S2c: mapped η on (−∞, ∞) does NOT work for the mean; the lateral condition has to be a DtN to the harmonic exterior (moves into S3)

Status 2026-11-18. RUN, negative. Script `a412/w_s2m2.py` (= w_s2m with η = c ξ/√(1−ξ²), c = 3, ξ Chebyshev; street ψ_k = 0 at η = ±∞; mean: W = 0, φ odd pair, ∂_ξφ = 0 at +∞).

- NE = 24: the coupled iteration converges (|ΔSrc| 1e-4 → 1e-11, 10 rounds), street probes close to 417 (|ω₁|(130) 2.117e-2 vs 2.095e-2), **but the mean is wrong**:
  momentum deficit at ∞ = −0.31 (inflow 1.37; must stay ≈ 1.4), xω₀(η=1, 500) = −2.60 vs −3.62.
- NE = 32: mean Newton stalls (29 its) once the street forcing is on; the alternation diverges.
- **Cause (analysis):** in any map sending η = ±∞ to ξ = ±1, the lateral rows of the ψ/φ equation degenerate (dξ/dη = 0 ⇒ B²φ ≡ 0 there), so the condition
  "u → 1 laterally" (Bφ → 0, which fixes the momentum deficit through Bφ(η) = −ν∫_{−∞}^η W) is not imposed by the PDE and must be imposed explicitly; but
  φ − φ_∞ ~ a/η (the potential/displacement tail) is non-smooth (√(1−ξ²)) in this map, and in the 1/(1−ξ²) map the condition again degenerates.
  The truncated-interval Neumann (Bφ = 0 at |η| = EM, 415–417) imposed it directly — that is why it worked, at the price of the EM dependence.
- **Conclusion:** the lateral boundary is not a resolution question. Its correct condition is the transmission to the **irrotational exterior O** (412 §1): for each harmonic,
  the potential field in |y| > Y(x) (k = 0: the displacement + Oseen far field; k ≠ 0: e^{ikΦ}e^{−|κ_k||y|}-type decay) as a DtN on |η| = EM.
  417's Robin rows for k ≠ 0 are the leading term of that DtN; k = 0 needs the displacement (harmonic) term. Same object as the inflow-deficit EM dependence.
- **Decision:** keep the truncated interval (w_s2m, 417) and build the lateral DtN as part of S3 (it is the W–O interface). The η map is shelved.
