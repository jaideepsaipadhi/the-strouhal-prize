# 618 — The remaining wake-sector defect sits in the outflow band 42<r<48 (local relative error 3–6%; 0.9–1.7% inside). Strip width (SY=18) and strip-fed row-B data (BB=1) do not help. The defect stays at 3.0%.

## Where the TC=1 defect sits in the wake (|θ|<30°; dwake.py)
| r | 5–15 | 15–25 | 25–35 | 35–42 | 42–46 | 46–48 |
|---|---|---|---|---|---|---|
| share of total defect | 6.4% | 3.4% | 4.1% | 8.2% | 14.7% | 16.2% |
| local relative error | 1.6% | 0.9% | 0.9% | 1.7% | 3.4% | **5.8%** |

About 31% of the whole defect is the wake outflow band, where the street crosses r = R.

## Tests (TC=1, DIP=−1, SH=0.25, NIT=4, NPER=5)
| variant | G defect |
|---|---|
| reference (617) | 3.01% |
| strip half-width SY=18 (from 12) | 3.00% |
| BB=1: row-B data from strip vorticity (gB), replacing the homogeneous Oseen radiation row | 3.25% (worse) |

gB uses a backward difference for ω_t, which is a first-order lag like the one 617 fixed, and a one-sided 3-point radial derivative from the strip. In its current form it adds error rather than removing it.

## Reading
- The disc's outer vorticity condition is the homogeneous Oseen radiation condition about **uniform** flow. In the wake at r = 48 the local deficit is about 0.2 (605), so the actual convection speed there is about 0.8U. A radiation condition with the wrong advection speed partially reflects or stores outgoing vorticity, giving O(u_d/U) ≈ 20% of the local outgoing perturbation. That is the right order for a 6% band error (only part of the field there is vorticity).
- The principled fix is to use the **local** convection speed in row B: ω_r = λ_loc(cosθ − 1)ω − ω_t/U_loc, with λ_loc = U_loc/(2ν) and U_loc(θ) from the orbit's mean flow at r = R. That is a one-line change in integ9c's OSEEN row, with U_loc tabulated per θ. Because the row then varies with θ, it couples the m modes. A cheaper version keeps m-diagonality by using one wake-weighted average speed.

## Budget unchanged from 617
At η=0.02 the weighted defect is 4.3%, which closes by about 5× at b = 10.5 and about 2× at b = 15.
