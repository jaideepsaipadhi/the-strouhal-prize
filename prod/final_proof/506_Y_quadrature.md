# 506: exactness of the Y quadrature

## Angle and time: exact
ū is band-limited: gal and the truncated lift have |m| ≤ 128, and |k| ≤ K = 10. So r_ω = ∂tω + u·∇ω − νΔω is a trigonometric polynomial in (t, θ) with |k| ≤ 20 and |m| ≤ 256. Its "tails" (10 < |k| ≤ 20 and 128 < |m| ≤ 256) are a finite set of modes, and discrete Parseval computes them exactly once the sampling is alias-free:
- time: NTT > 4K = 40;
- angle: NTH > 4M = 512.

The 503 run (NTT 64, NTH 768) satisfies both. **yest's default NTH = 384 aliases and must not be used.**

So the m-tail and k-tail numbers are exact norms of exact modes, not estimates. What is not yet rigorous for them is the dual-norm weight, not the size.

## Radius: not exact
Elements r ∈ [10, 16] on Lz12m/ck3 (NTH 768, NTT 44):

| element | NG 4 | NG 12 | NG 24 |
|---|---|---|---|
| [10, 12] | 4.3e-4 | 6.9e-4 | 4.4e-4 |
| [12, 14] | 7.7e-4 | 1.17e-3 | 1.23e-3 |
| [14, 16] | 4.2e-4 | 3.9e-4 | 4.4e-4 |
| radial Y, r < 16 | 4.75e-6 | 6.32e-6 | 6.18e-6 |

- Element norms do not converge monotonically in NG. The integrand is not a smooth per-element function: gal is polynomial per element, but the lift comes from a tabulated interpolant (liftlib) with its own knots inside elements.
- The radial Y sum moves about 30% from NG 4 to NG ≥ 12. **Doc 503's 8.2e-6 should be read as about 1e-5.**
- Making this rigorous requires the exact Biot–Savart lift (or a lift that is a polynomial per gal element times known 1/r powers). Then r³·r_ω is a polynomial per element and Gauss quadrature with enough points is exact. This is the "exact lift" item on the ledger, now shown to be needed for the quadrature too, not just for rigour.
