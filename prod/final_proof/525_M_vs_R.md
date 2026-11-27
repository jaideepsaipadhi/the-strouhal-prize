# 525 — Y₀ is controlled by M/R. Raising M at R = 48 beats moving R inward.

## Requirement (523/524)
b ≈ 300 (amplitude mode: κ_eff/λ_a ≈ 3.5·73, plus b_⊥ ≈ 65). L = 4, (1 − Z₁)² = 0.25. **Y₀ ≲ 1.0e-4 is needed.** R = 48 has 2.6e-4.

## Angular spectrum of the orbit's vorticity (R48_1, `spec.py`)
√(Σ_k |ω_{k,m}(r)|²), normalized by the low-m peak:

| r | m=32 | 64 | 96 | 112 | 128 |
|---|---|---|---|---|---|
| 12 | 4.5e-2 | 4.6e-4 | 3.4e-6 | 2.3e-7 | 2.1e-8 |
| 20 | 1.6e-1 | 9.4e-3 | 4.3e-4 | 7.9e-5 | 2.5e-5 |
| 36 | 2.2e-1 | 3.2e-2 | 5.0e-3 | 1.8e-3 | 1.2e-3 |
| 44 | 2.5e-1 | 3.4e-2 | 7.2e-3 | 3.2e-3 | 2.5e-3 |

**The tail is exponential in m/r:** |ω_m(r)| ≈ e^{−c·m/r}, where the fitted rate × r is c = 2.1 (r = 20), 2.3 (r = 36), 2.0 (r = 44). This is the
vortex-core width (≈ 2 radii) seen in angle. The flattening at m = 128 for r ≥ 36 (2.5e-3 against a trend of about 1.5e-3) is the truncation pile-up,
i.e. the Gibbs ringing of 521.

So the out-of-band products, and hence Y₀, scale like e^{−2.1 M/R}:
- **Predicted:** R 48 → 36 at M = 128 gives e^{−2.1·128(1/36 − 1/48)} = 1/6.
- **Measured:** 2.6e-4 → 6.5e-5, i.e. 1/4. The response integrates over r ≤ R, so it is slightly less sensitive. Consistent.

## The decision: raise M, keep R = 48
At R = 48, the clean coupling with Ω* = 0.3831585 that matches R = 60:

| M | predicted Y₀ | 2Y₀bL at b = 300 |
|---|---|---|
| 128 | 2.6e-4 (measured) | 0.62 |
| 160 | ≈ 6.5e-5 | 0.16 |
| 176 | ≈ 3.2e-5 | 0.08 |
| 192 | ≈ 1.6e-5 | 0.04 |

(Dividing by 4 instead of 6 per Δ(M/R), as measured, gives M = 176 → 6e-5 → 0.14, which still passes.)

Moving R inward gains the same factor, but it costs the W-coupling problems of 521 (inconsistent exterior construction at R = 36, and the Ω bias).
Raising M costs only gal's angular resolution. Cost scales ≈ M log M, so 176/128 means about 1.4× per Newton solve. **M = 176 at R = 48 is the target.**

## Next
1. Re-solve gal at R = 48 with M = 176, seeded from R48_1 padded with zeros in m. Keep closure g48_sec for m ≤ 128. For m > 128 use DTN,
   which is accurate there since the out-of-band field is exponentially small at r = 48.
2. Re-measure the 520 Y₀ proxy at M = 176, and check that Ω* is unchanged.
