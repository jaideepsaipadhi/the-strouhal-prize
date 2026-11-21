# 465 — Rigorous strain envelope for the computed orbit; near-field count 110 → 127

This script replaces the sampled strain field, which used finite differences, 16 phases and a 2% guard. It does that with a bound that is rigorous up to float rounding.

## The quantity bounded

The strain is s = |λ₁ − λ₂|/2 of Hess ψ, where ψ is the total field: base + gal + wake lift, exactly as the orbit defines it. In polar form,

Q := 4r⁶s² = A² + 4B², with A = r³ψ_rr − r²ψ_r − rψ_θθ and B = r²ψ_rθ − rψ_θ.

**Cells.** Take the union of the gal element boundaries and the lift-table nodes, then grade it: cell width ≤ min(0.1, 0.004 + 0.1(r − 1)), which resolves the wall layer. On each cell, A and B are polynomials in r:
- gal contributes degree p + 1 = 11;
- the lift (quintic/cubic Hermite) contributes ≤ 6;
- the base (r − 2 + 1/r) contributes 2.

So Q has degree d_Q = 22.

## Nested supremum

- **In r.** Ehlich–Zeller on N + 1 = 6d_Q + 1 Chebyshev–Lobatto nodes, applied one-sidedly to Q − λr⁶ with λ = max_i Q_i/r_i⁶. This gives sup Q/r⁶ ≤ λ(1 + (b/a)⁶(sec(d_Qπ/2N) − 1)/2). The factor κ is at most about 2.5%.
- **In (θ, t).** At each node Q is a trig polynomial, of degree ≤ 2·256 in θ and 2·10 in t.
  - Global maximum: there ∇Q = 0, because Q is periodic. So the correction is second order: ½ hᵀ sup|∇²Q| h, with sup|∇²Q| bounded by absolute coefficient sums. The relative correction is ≤ 1.5% on a 2048 × 128 grid.
  - Per θ-bin (512 bins): a local Taylor bound at the nearest grid point. That is Q(g) + |Q_θ(g)|h_θ/2 + |Q_t(g)|h_t/2 plus the global second-order term, with Q_θ and Q_t evaluated exactly by FFT.
  - The first-order coefficient-sum version is killed. It raised the floor of the envelope in low-strain regions, and the count rose to 198 under it.

## Results (b = 14)

| | rigorous | sampled before |
|---|---|---|
| s_max | **3.310** (at the wall) | 3.273 sampled, 3.32 with the 2% guard |
| s̄(r), r ≳ 2 | | 2–7% below the rigorous envelope |

The sampled field underestimated: it used only 16 phases, plus FD error.

With the rigorous envelope, cert_near.py (ε = 0.2, η = 0.05, n = 1040) gives:
- **M_p = 81**;
- head dimension **2916** (|m| ≤ 72);
- **N̄ = 127**. The lowest eigenvalue is −0.366 and the next one up is 0.0528.

## Remaining caveats

1. **True orbit vs computed orbit.** The true orbit's strain is bounded by s_env + C·r_NK, where r_NK is the Newton–Kantorovich radius. That term is added once the NK radius exists.
2. **Float rounding.** Interval FFT, or a rounding-error budget, is still to do.
3. **Envelope inside the matrices.** cert_near currently samples the step envelope at quadrature points. The rigorous version uses the exact Fourier coefficients of the step function in θ (a sinc formula) and per-cell radial quadrature.
