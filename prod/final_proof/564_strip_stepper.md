# 564 — W linear stepper, step 2: the strip stepper (strip.py, stripbase.py) is built and the standalone tests pass

## Scheme
- Cartesian strip x ∈ [36, 200], |y| ≤ 12, h = 0.25 (657 × 97). Perturbation vorticity ζ.
- Equation: ζ_t + Ū(t)·∇ζ − νΔζ = −u·∇ω̄(t), with u = BS(ζ) (+ external field for the coupling).
- Explicit RK4 with dt = 0.05 (the diffusion limit h²/4ν = 0.39 and advective CFL 0.2 are both satisfied).
- 4th-order central differences for ∇ and Δ.
- Free-space Biot–Savart by zero-padded FFT convolution.
- Boundaries: inflow and lateral ζ fixed (0 standalone; the disc supplies the inflow in the coupled version); outflow upwind.

## Base fields from the W dump (563)
- **ω̄:** mean ω₀ = Wv/x, plus harmonics ω_k = a_k e^{ikΦ₁}, k ≤ 6.
- **Mean velocity from W's mean stream function:** U = 1 + ∂_yφ, V = −∂_xφ. Validated against gal at x = 47:

| y | 0 | 2 | 4 | 6 |
|---|---|---|---|---|
| gal U_x | 0.7969 | 0.8324 | 0.9136 | 0.9821 |
| W (1 + φ_y) | 0.7992 | 0.8375 | 0.9047 | 0.9836 |

  About 0.5–1%.
- A first attempt took the mean velocity as the BS of the strip vorticity alone. It gave 0.821 at y = 0: it misses the induced field of the vorticity
  upstream of x = 36. Hence W's φ.
- **Harmonic velocities:** BS of ω_k over the strip. This is approximate: it misses the upstream part, as above, by a few percent.
  *To be replaced* by W's own k ≥ 1 stream data (ps_k/H_k) once their convention is decoded.

## Tests
| test | result |
|---|---|
| BS of a Gaussian blob (Γ = π) at r = 5 vs the point vortex Γ/(2πr) | 0.10000 vs 0.10000 |
| (a) Gaussian blob (a = 1) in uniform flow, no base vorticity, T = 8, against the exact translate-and-diffuse solution | rel. L² error **3.9e-3** (h = 0.25, 4th order; 9.3e-2 with 2nd order; 5.5e-2 at h = 0.5) |
| full base flow, blob at (50, 1), one period | stable. ‖ζ‖/‖ζ₀‖ = 0.87 → 0.58; the peak moves 50 → 62 (speed ≈ 0.85, the centreline deficit) |

**Cost:** 39 s per period in Python/numpy (657 × 97, RK4, 4 BS FFTs per stage). C/FFTW would be several times faster.

## Next
1. **Coupling to the disc (integ6c):**
   - (i) Disc → strip: the disc's vorticity on 36 < x < 48 is the strip's inflow/overlap data.
   - (ii) Strip → disc: the strip's BS velocity at the disc quadrature points (for r > 36: the wake part) enters the disc's source term −u·∇Ω.
   - Both at each RK/SDC substep. Simplest first version: Lie splitting per dt with lagged exchange.
2. **Test (b):** the 560 RO-convergence. The coupled disc(48) + strip(200) result should match a coupled disc(36) + strip run; the RO^{−0.6} drift
   should disappear.
