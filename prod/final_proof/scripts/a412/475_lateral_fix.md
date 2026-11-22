# 475 — W lateral-data fix: the H expansion was evaluated where it diverges

## Bug

W's lateral Dirichlet data came from ψ_ext = BS(W) + H + y, where H = Σ d_m r^{−|m|} e^{imθ} is fitted on gal's trace at r = RP = 100. That exterior expansion is valid only for r > RP. The lateral nodes at x ∈ [60, 100] have r ≈ 62–99, so evaluating H there amplifies the fitted coefficients by (100/r)^{|m|} with |m| up to 128. (Diagnosed with latchk.py.)

ψ_ext against gal's own ψ at the 34 lateral nodes inside r < 99:

| k | relative error | absolute error |
|---|---|---|
| 1 | **82%** | 1.1e-2 |
| 2 | 920% | 6.7e-4 |

**Fix (couple.py, LATGAL=1, default).** Lateral nodes inside r < RP take gal's own ψ_k, φ and Neumann data.

## Effect on the EM sensitivity of W

Same gal orbit, W at EM = 8 vs EM = 11, relative max|ΔW| (wcmpW.py):

| x | k | before | after |
|---|---|---|---|
| 65 | 0 | 4.5e-3 | 4.8e-4 |
| 65 | 1 | 6.5e-3 | 5.5e-4 |
| 85 | 0 | 2.1e-3 | 6.0e-4 |
| 85 | 1 | 1.3e-2 | 2.2e-3 |
| 150 | 1 | 4.9e-2 | 3.9e-2 |
| 300 | 1 | 7.3e-2 | 1.0e-1 |

- **Overlap and mid field (x ≤ 100):** about 10× less EM-sensitive. The street is now robust to about 1e-3.
- **Downstream (x ≥ 150):** still sensitive. There the lateral nodes have r > 100 and use ψ_ext. Its BS part comes from the previous W truncated at |η| ≤ EM, and H converges slowly near r ≈ 100–150.
  - This affects the far-wake street, whose amplitude is ≤ 1.4e-2 and falling.
  - For the certificate, x > X ≈ 100 is Theorem-A territory.

## Re-loop with the fix (/tmp/F, EM = 8)

| round | step \|f\| | Newton \|R\| | Ω |
|---|---|---|---|
| 1 | 6.98e-4 | 5.0e-8 | 0.3831340 |
| 2 | 8.3e-5 | 4.9e-8 | **0.3831325** |
| 3 | 4.5e-5 | stopped | — |

- At round 2, St = 0.1219549 and C_D = 1.405101.
- **Ω moved by −2.6e-5 from the pre-fix 0.3831584.** That is at the edge of the old ±3e-5 band, so the old band was not conservative.
- The gal–W overlap of the new pair is still 2–3e-5 absolute. But that number is self-consistency of a coupled fixed point and has no value as an error estimate. The EM test is the meaningful check.

## Next

1. **Downstream lateral data.** BS from W with the domain widened for the source only, plus an H fit on a circle R_H > 100 sampled from W itself. Or a far-field Robin/DtN in y built from the exterior Oseen street.
2. **Re-loop at EM = 11 and compare fixed points** (Ω and the overlap street).
3. **A residual estimator for the glued field.** That gives Y.
