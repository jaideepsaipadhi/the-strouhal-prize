# 482 — Count on D′ = {1 < r < 17}, and the interior-pressure term honestly

## Count

stokes_gal2d, b = 17, J = 56, M = 48. These are sampled-envelope Galerkin counts; the rigorous route adds about ×1.3.

| δ | 0.05 | 0.1 | 0.15 | 0.2 |
|---|---|---|---|---|
| count | 127 | **206** | 291 | 374 |

The Weyl estimate in 481 was 215 at δ = 0.1, which matches.

## Interior pressure J_int = 2∫χχ′ p_int[v] v_r

**Identity.** −Δp = 2∂_iU_j ∂_j v_i = ∂_i∂_j(2(U−U_∞)_j v_i), using div U = div v = 0. The U_∞ part drops because R·v = 0. Hence

p = 2 R_iR_j((U−U_∞)_j v_i), and ‖p‖ ≤ 2‖(U−U_∞) ⊗ v‖ (whole-plane model; the wall correction is the harmonic part already handled in 478/481).

**Localised estimate.**
- In the wake sector of the annulus, |U − U_∞| ≈ 0.3 at x ≈ 10. That gives |J_int| ≲ (2/L)·2·0.3·|v|² ≈ 0.12 at L = 10.
- Off the wake, |U − U_∞| ≈ 1/r² and the term is negligible.
- **The crude bound fails at L = 10** (0.12 against δ/2 = 0.05). It passes only for L ≳ 25. That needs a count on r < 32, about 730 modes at δ = 0.1, for a cost of roughly 2.5·10⁴.

**Better.** J_int is a quadratic form. The crude bound uses Cauchy–Schwarz between p[v], which lives where (U−U_∞)v is supported (mostly the wake), and χ′v_r, which lives on the annulus. The true form value is probably much smaller. To know, it has to be assembled as a matrix: a pressure Poisson solve per basis function on D′ ∪ annulus, added to the comparison form. **[O, the deciding computation]**

## Where the certificate stands

| scenario | cost |
|---|---|
| (a) J_int as a matrix shifts the count only mildly | b + L = 17, ≈ 206 × 1.3 + 10 + 21 ≈ 300 slow functionals, **≈ 8·10³ period-integrations** |
| (b) the crude bound is what we get | L ≈ 25, **≈ 2.5·10⁴** |

Both are finite and parallel. Neither is small.
