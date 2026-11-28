# 578 — The 2.7% exact-nesting floor is radial resolution of the perturbation basis. With p=10 elements the floor is 0.47% at T/2.

## Diagnosis
Nested-run defect against the exact ∂_t x̄(t) (576 setup, default basis):

| t | 0.1 | 0.2 | 0.3 | 0.5 | 1 | 2 | 4.1 | 8.2 |
|---|---|---|---|---|---|---|---|---|
| r<3 | 0.0057 | 0.0084 | 0.0106 | 0.0146 | 0.022 | 0.033 | 0.059 | 0.084 |

The defect grows like √t near the wall, which is a diffusive wall-layer signature.
- The perturbation weak form differs from gal's orbit weak form. Both converge to the PDE: the strong check of 577 is ≤5e-3 at the wall.
- ∂_t x̄(t) is gal's discrete eigenvector. It lies in the radial space but does not exactly satisfy integ's Galerkin equations, and the wall layer amplifies the mismatch.
- The m=0 boundary term −νRωφ_r (env M0Q/M0V1) and the Q̇ term (QSGN) are both negligible.

## Refinement (same orbit, same nesting data computed in each basis)
| perturbation basis | dofs/m | defect r<10 / 20 / 30 / 40 / 48 at T/2 |
|---|---|---|
| default (gal basis, p=8) | 177 | 0.0273 / 0.0220 / 0.0212 / 0.0241 / 0.0296 |
| RREF=1.5, PG=8, RWALL | 259 | 0.0184 / 0.0146 / 0.0140 / 0.0160 / 0.0204 |
| **RREF=1.5, PG=10, RWALL** | 345 | **0.0047 / 0.0032 / 0.0031 / 0.0042 / 0.0076** |

μ (r<20) is 0.9998–1.0000 throughout. p-refinement is far more effective than h-refinement. RREF<1.5 breaks the single-vertex end condition in export2, so it can't be used.

## Consequence
- With exact exterior data, the disc and the Oseen row-B framework reproduce the phase mode to 0.3–0.5% over T/2.
- **Every period-map computation must use the p=10 basis.** All earlier numbers used the p=8 gal basis, which carries a ~3% wall-layer error.
- The remaining task is the exterior data: the coupled strip with a far-wake row-A correction, in the well-conditioned Robin form. Next is to rerun couple_abc on c48S.
