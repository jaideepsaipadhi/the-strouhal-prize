# 563 — W linear stepper, step 1: W's base fields reconstructed on physical (x, y) and validated against gal on the overlap

## W dump format (w_s3.py DUMP; W48_1/w.npz)
- Nodes (xf, ef) = (x, η) with η = y/√(νx). There are 13 x-domains (edges XE = 36, 42, 48, 56, 64, 83, 114, 156, 215, 295, 559, 1057, 2000, plus an
  algebraic-mapped last domain), Chebyshev in s = ln x (ND = 20, NDL = 20) × Chebyshev in η (NE = 40, |η| ≤ EM = 8).
- **Mean vorticity:** ω₀(x, y) = Wv(x, η)/x. This is the "x·ω₀" of w_s3's PROBE line.
- **Street harmonics:** ω_k(x, y) = a_k(x, η)·e^{ikΦ₁(x)}, with the slaved phase Φ₁(x) = ∫_{X0}^x −Ω/(1 − UC0√(130/s))ds, X0 = 36 and UC0 = 0.0245.
  This is the PHASE = slaved convention, with k ≤ KW = 6.

## Validation against gal (R48M176) on the overlap
| x | quantity | gal | W reconstruction |
|---|---|---|---|
| 47 | ω₀(y = −6, −4, −2, 0, …) | 0.0212, 0.0351, 0.0423, 0.0416, 0.0331, 0.0182, 0 | 0.0214, 0.0352, 0.0419, 0.0410, 0.0326, 0.0180, 0 |
| 47 | ω₁(y = −6, −4, −2, 0) | −0.0130−0.0019i, −0.0230−0.0203i, −0.0238−0.0408i, −0.0220−0.0457i | −0.0130−0.0022i, −0.0228−0.0203i, −0.0237−0.0404i, −0.0220−0.0457i |

**Agreement to about 1%** (linear interpolation on W's nodes, which is the interpolation floor). The base vorticity on the strip x ≥ 36 is now
available as ω̄(x, y, t) = ω₀ + 2Re Σ_k ω_k e^{ikΩt}.

## Stepper design (next steps)
1. **Grid:** Cartesian strip x ∈ [36, X1], |y| ≤ Y(x), with uniform h ≈ 0.25 near x = 36 coarsening downstream. The local κ_W ≈ 2 needs only h ≲ 0.5
   (540). A first version uses uniform h = 0.25, x ≤ 200 (k ≠ 0 decay by e^{−2}) and |y| ≤ 12: about 650 × 100 points.
2. **Equation:** ζ_t + Ū·∇ζ − νΔζ = −u·∇ω̄, with u = BS(ζ) plus the disc's induced velocity. Ū is from W's stream function (phi, ps_k) or by BS of ω̄
   plus the free stream. IMEX: implicit diffusion (FFT/sine), explicit advection and source. H = 0.1, SDC M3K3.
3. **Biot–Savart:** free-space kernel by zero-padded FFT convolution over strip ∪ (disc vorticity mapped to the grid), plus the cylinder image.
4. **Coupling:** disc ↔ strip on the overlap 36 < x < 48. The disc's vorticity there is the strip's inflow; the strip's BS field is evaluated at the
   disc's quadrature points and enters the disc's source term. That is the 560 feedback.
5. **Tests:**
   - (a) A free Oseen packet, against the analytic solution.
   - (b) RO-convergence of the 560 near-body test, which should now converge in the strip length instead of the RO^{−0.6} drift.
   - (c) The Krylov multipliers of the coupled model, against 522 (0.63 pair, near-1 pair).
