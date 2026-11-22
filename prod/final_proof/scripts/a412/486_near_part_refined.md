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
