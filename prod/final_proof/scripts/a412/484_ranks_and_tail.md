# 484 — J_int ranks by SVD (far smaller than 483's analytic counts), and the Neumann-tail bookkeeping

## 1. Ranks of the nonlocal pressure couplings

The model uses |W| = 1/r² plus the Oseen wake deficit 0.7/(2√(πνx)) e^{−y²/4νx}, with the near wake ×1.5 inside D. The kernel is 2∂_i∂_j log|x|/2π. Targets are annulus cells weighted by 2|χ′|; sources are weighted by |W|.

| sources → annulus | ‖T‖ | rank at 1e-2 | 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|---|---|
| D (r < 7) → [9, 15] | 0.052 | 6 | 20 | 38 | 58 |
| D → **[11, 16]** | 0.043 | 4 | **12** | 22 | 32 |
| D → [12, 17] | 0.038 | 4 | 10 | 18 | 26 |
| downstream strip → [9, 15] | 0.018 | 2 | 6 | 12 | 18 |
| downstream strip → **[11, 16]** | 0.021 | 2 | **8** | 12 | 18 |

**Reading.** The remainder only has to be ≪ δ/2 = 0.05, so a 1e-3 tolerance (2% of the margin) is enough. That needs **about 12 functionals for the D-sources and about 8 downstream**, not 75 + 35.

The downstream coupling's *total* norm is 0.021, so it could even be bounded outright. That uses 40% of the margin, so compress it instead.

## 2. Revised count at δ = 0.1, with χ′ on [11, 16] and D′ = {r < 16}

| contribution | slow functionals |
|---|---|
| D′ count: 206 · (16/17)² ≈ 183, × 1.3 rigour | ≈ 238 |
| near-part potential: w = 4·(1/5)·0.3 ≈ 0.24 on A∩S, area ≈ 30 | +14 |
| wall-pressure g_m (481) | +10 |
| D-source pressure functionals | +12 |
| downstream pressure functionals | +8 |
| mid field (union) | +21 |
| **total** | **≈ 300** |

**Cost ≈ 2 · 300 · 13 ≈ 7.8·10³ validated period-integrations.** That is scenario (a) of 482, reached without the pressure-matrix computation.

## 3. Neumann tail: the period count K, done properly

Setup:
- per step ρ = 1 − δ′τ, with δ′ ≈ δ/2 = 0.05 in the X-norm of 478 after the κθ absorption;
- one period gives ρ^S = e^{−δ′T} = e^{−0.82} = 0.44;
- the weight conversion costs C_w = 33 (472).

Then

‖Σ_{k ≥ K} R^k g‖ ≤ C_w e^{−δ′KT} / (1 − e^{−δ′T}) · |g| ≈ 59 e^{−0.82 K} |g|.

For a tail of ≤ 1e-3 relative to the Schur-complement margin, this needs **K ≥ 13.4 periods**, which matches the K ≈ 13 used above. The tail estimate is now [P] modulo C_w, whose input is the 472 bound.

## 4. What is left (no structural items)

| item | status |
|---|---|
| rigorous \|W\| envelope (for w and the SVD weights) | [C] via 465 machinery: first derivatives of ψ, same polynomial × trig structure |
| explicit G₁ = sup(\|∂_t U\| + \|∇∂_t U\|) for 478 | [C], same machinery |
| D′ = {r < 16} count via the rigorous route (464 code at b = 16) | [C] |
| mid-field exact kernels (467) | [C], built inside the integrator |
| interval arithmetic everywhere | [C] |
| validated integrator (forward, adjoint, multi-period, X-norm defects) | [O], the build |
| orbit loop: k = 1 sensitivity at 1e-4 (480) | [O] on the orbit side |
