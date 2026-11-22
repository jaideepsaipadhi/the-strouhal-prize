# 486 — Near part of J_int, refined: a core/rest split gives 121 → 85 modes

Split the near sources into the wake core S = {7 ≤ r ≤ 15, x > 0, |y| ≤ Y_c} and the rest.

- **Core sources** pair only with targets in the padded core A ∩ {|y| ≤ Y_c + pad}. The pairing of core sources with targets beyond the pad is separated by ≥ pad, so it has a smooth kernel and goes low-rank into P (as in 484).
- **Rest sources** (|W| ≤ 0.09–0.18) pair with all of A by Young's inequality with one global λ.

Weyl cost from the rigorous |W| envelope (485), with A = [9, 15]:

| Y_c | pad | core | rest | total |
|---|---|---|---|---|
| 3 | 2 | 42.0 | 42.8 | **84.8** |
| 4 | 2 | 46.9 | 40.0 | 86.9 |
| 6 | 2 | 56.1 | 36.4 | 92.5 |
| 8 | 2 | 66.9 | 33.3 | 100.2 |

**Best: about 85 modes plus about 5 low-rank functionals, against 121 in 485.**

The "rest" term stays near 40 because Young's inequality with a single λ spreads it over all of A. Further recursive splitting gains slowly. **The exact quadratic-form assembly (482) remains the real fix.**

Revised total ≈ 390 − 36 + 5 ≈ 360 functionals, so about 9.4·10³ period-integrations.

## Rigorous-route count on D′ = {r < 15} at δ = 0.1 (464 machinery, 465 envelope)

Run: cert_near.py with ε = 0.2, η = 0.05, n = 1250, BR = 15, and the strain envelope sups_strain_15 (rigorous s_max = 3.310).
- C_h = 0.0217. The E-condition holds: 0.0336 ≤ 0.04.
- Tail coverage: m ≥ M_p = 84 is handled pointwise.
- Head dimension 3310 (|m| ≤ 77).
- **N̄ = 209**. The lowest eigenvalue is −0.369, against the threshold 0.105; the next one up is 0.1051, so the margin is thin there.

This matches the Galerkin × 1.3 estimate (208).

## Certificate total, now from computed pieces

| piece | functionals |
|---|---|
| D′ count | 209 |
| near J_int | 85 + 5 |
| wall g_m | 10 |
| D-source J_int | 20 |
| downstream J_int | 10 |
| mid field | 21 |
| **total** | **≈ 360** |

**Cost ≈ 2·360·13 ≈ 9.4·10³ period-integrations.**
