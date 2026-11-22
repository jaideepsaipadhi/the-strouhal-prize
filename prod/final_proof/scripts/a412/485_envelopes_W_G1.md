# 485 — Rigorous envelopes for |U − U_∞|, ∂_tU and ∇∂_tU (orbit_sups QTY = W, DTU, DTGU), and their consequences

## Code

orbit_sups.py generalised to sums of squares of polynomial × trig fields:
- W: r⁶|∇(ψ−y)|²;
- DTU: r⁶|∂_t∇ψ|²;
- DTGU: r⁶‖Hess ∂_tψ‖²_F.

Same nested Ehlich–Zeller and second-order (θ, t) corrections as 465, with degree d_Q = 2(p+2) for W and DTU. Orbit Lg6, r ≤ 18.

| quantity | sup on r < 7 | sup on r < 16 | max relative grid correction |
|---|---|---|---|
| \|U − U_∞\| | 1.13 (at r ≈ 2.75) | 0.97 (r ∈ [7, 16]); **median 0.06** | 0.7% |
| \|∂_tU\| | 0.063 | **0.117** | 2.6% |
| \|∇∂_tU\| | 0.077 | **0.116** | ≈ 5% |

## Consequences

**1. G₁ = 0.117 + 0.116 = 0.233 (478).** The absorption needs κθ ≥ 2G₁²/(νδ) = 27 at δ = 0.1, for example θ = 0.05 and κ = 540. Harmless.

**2. The near part of J_int is larger than 483 estimated.** The time-sup of |W| includes the street velocity (≈ 0.6–0.97 in the wake sector at r = 7–16), not just the mean deficit (≈ 0.3). Using Young's inequality with an optimal global λ,

|J_near| ≤ ∫(4λχ²χ′² 1_A + λ^{−1}|W|² 1_N)|v|²,

over N = {7 < r ≤ r₂}. The Weyl cost with the rigorous envelope is:

| annulus A | extra modes |
|---|---|
| [11, 16] | 149 |
| **[9, 15]** | **121** |

483 had +14. Its model |W| ≈ 0.3 was wrong.

**3. The SVD couplings (484) scale with |W|.** The downstream norm becomes ≈ 0.04, with rank about 8–10 at 1e-3. The D-source coupling is unchanged, since |W| ≈ 1 was already assumed there.

## Revised total at δ = 0.1, with A = [9, 15] and D′ = {r < 15}

| contribution | slow functionals |
|---|---|
| D′ count: 206 · (15/17)² · 1.3 | ≈ 208 |
| near-part potential | +121 |
| wall-pressure g_m | +10 |
| D-source functionals (1e-3) | +20 |
| downstream functionals | +10 |
| mid field | +21 |
| **total** | **≈ 390** |

**Cost ≈ 2 · 390 · 13 ≈ 1.0·10⁴ period-integrations.**

## Cheaper option still open

The near part is now the largest extra. It comes from Young's inequality with a single global λ applied to a Calderón–Zygmund pairing. Assembling J_near as an exact quadratic form in the D′ Galerkin basis (the pressure-matrix computation of 482) would very likely recover most of the 121. That is a one-off code item, not a structural one.
