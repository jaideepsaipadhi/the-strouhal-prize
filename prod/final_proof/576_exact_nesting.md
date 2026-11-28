# 576 — Exact nesting: with the phase mode's own boundary data imposed, the disc has a 2.7% defect at T/2, concentrated in the wall layer. The cut is no longer the limiting error.

## Conditioning of the closures (phase mode at t=0)
- Dirichlet ψ(R) from BS(disc ω) + BS(exterior ζ): **badly conditioned**. ψ_1(R) = 0.0034 is the small difference of +0.058 (disc) and −0.055 (strip) − 0.001 (far wake 200<x<3000, far.py). A 1–2% error in either part gives a 30–60% error in ψ(R). This explains why circ + BS-data (575, 0.375) is worse than circ.
- Row-A Robin data R ψ_r + m ψ = 2m ψ_ind: **well conditioned**. Actual −0.1102 against strip −0.1057 (4%), and −0.1076 once the far wake is added (2.3%). The no-cancellation form is the right one (574's ABC).

## Exact-nesting test (nest.py)
Every step gets the exact phase-mode boundary data: row-A data q_m(t) = y_p − s·y, the m=0 ψ(R) via GBC, and row-B data g_m = (ω_r − Xω)(R). All are taken from ∂_t x̄(t), computed analytically from the orbit coefficients (phaseall.py, every step).

| run | r<10 / 20 / 30 / 40 / 48 | μ (r<20) |
|---|---|---|
| t=0.5, row A data, natural ω | 0.0092 / 0.0086 / 0.0087 / 0.0102 / 0.0128 | 0.9995 |
| t=0.5, + Oseen row B | 0.0052 / 0.0050 / 0.0052 / 0.0066 / 0.0097 | 0.9996 |
| T/2, row A + GBC + Oseen | 0.0273 / 0.0220 / 0.0212 / 0.0241 / 0.0296 | **1.0000** |
| T/2, + row-B data | 0.0271 / … (|g| ≤ 1e-4, so Oseen leading order is already exact enough) | 1.0000 |
| T/2, H = 0.05 | identical | |

By radius (T/2): 0.117 (1<r<1.1), 0.098 (1.1–1.5), 0.082 (1.5–3), 0.026 (3–10), 0.020 (10–30), 0.039 (30–48). The defect is mostly m=0–5.

## Reading
- With exact data the cut is no longer the dominant error (0.03 at r<48, against 0.18 for circ).
- **A 2.7% floor remains even with exact boundary data. It is H-independent (and MM-independent, 573) and largest in the wall layer.** μ is 1.0000, so the error does not change the multiplier but rotates the eigenvector.
- The orbit's strong residual near the wall is 1e-13, so the floor is an inconsistency between the perturbation operator and the orbit's equations near the body: base-field assembly (base_fields + core._derive at rq), the KO truncation of the background, or the lift and base terms. **This is the next item**: a direct check that L·∂_t x̄ = ∂_t² x̄ at t=0, pointwise in r, which isolates the offending term without time stepping.
- The coupled model's remaining excess (0.089 vs 0.027) comes from the exterior data (strip extent, far wake). The well-conditioned row-A form with a far-wake correction should close most of it.
