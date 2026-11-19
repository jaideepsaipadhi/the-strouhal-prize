# 409 — Domain truncation with the present outer BC: not a 25-unit layer but a global, slowly decaying error. The domain can equal R₀ only with an exterior-consistent BC

Status: 2026-11-18. RUN (three Re = 50 orbits, same M = 48, K = 10, DTN outer rows).

| domain R | size | St | Ω | C_D |
|---|---|---|---|---|
| 100 | 12,10,48,10 | 0.11842 | 0.37202 | 1.3969 |
| 140 | 14,10,48,10 | 0.12381 | 0.38897 | 1.4336 |
| 180 | 16,10,48,10 | 0.12466 | 0.39163 | 1.4459 |

- **Ω moves by 4.5 % (100 → 140) and 0.7 % (140 → 180).** The truncation error is global (the frequency, hence every harmonic), not confined to the last ~25 units, and
  it decays only geometrically in R (ratio ≈ 0.16 per 40 units). Field comparisons (140 vs 180) on r ≤ 100: k = 0 ≈ 1 %, k = 1 up to 6–12 %, k = 2 up to 13–60 % near r = 80–99.
  At this resolution (‖PF‖ ≈ 0.1, 408) these differences are partly discretisation error.
- **Consequence:** with the present outer rows (exact DTN for k = 0, m = 0; symbol/uniform-Oseen DtN for k ≠ 0), reaching truncation error ~1e-8 would need an enormous domain.
  Pushing the domain out does not converge fast enough to be a strategy. **The outer boundary condition must be made consistent with the proof's exterior model.**
- **Design (domain = R₀):** pose the orbit problem on r ≤ R₀ with the outer rows = the exact transmission to the exterior description the proof already uses beyond R₀
  (Option E): k = 0, the far-wake (group A) operator (Oseenlet + similarity-variable OU profile); k ≠ 0, the street/Oseen exterior (312 street solver), each as a DtN or
  matching row at r = R₀. Then (i) the domain equals R₀ (= 100, or the 85–90 floor), (ii) there is no truncation error, because the exterior is part of F, and (iii) the EXT-XBAR
  glue residual vanishes by construction. What remains is the exterior model's own residual, which the proof already budgets.
- **Owed:** build the k ≠ 0 street DtN (linearised exterior response to traces at R₀, from 312/343) and the k = 0 far-wake DtN as gal outer rows, validated against
  R = 140/180 orbits. This is the main item for "domain ≤ R₀".
