# 517 — Integrator stage 3 (rigorous defect): decomposition, and the one non-spectral term

The integrator defect on a step [t_n, t_n + H] splits into four pieces. Each gets its own rigorous bound.

| piece | what | bound route | size now |
|---|---|---|---|
| (a) time | U(t) is not polynomial on the step | Taylor U to degree J in t; remainder ≤ Σ_k \|U_k\|(\|k\|ΩH)^{J+1}/(J+1)!, coefficient sums as in 465. With kΩH ≤ 0.15, J = 6 gives about 1e-9 relative | ≤ 1e-9 |
| (b) polynomial part | defect of the Lobatto polynomial with the Taylor U | a polynomial in s of degree M − 1 + J; its squared L² norm is integrated exactly by Gauss–Legendre (spatial norms exact by Parseval in θ and Chebyshev quadrature in r) | ≈ 5e-8 (516) |
| (c) θ product tail | the part of U·∇w beyond the kept modes | exact on a 2× padded grid, since products of trig polynomials are trig polynomials | 2.7e-8 at NT 384 (516) |
| (d) **r-interpolation of U** | the integrator uses the global Chebyshev interpolant I_N U, while the true U is piecewise polynomial on gal's C² elements plus the lift | **new**, below | **2e-7 – 1e-6** |

## (d) measured (interp_test.py, Ls5 orbit, r ∈ [1, 15], 400 off-node test radii, sup over θ)

| NR | k = 0 | k = 1 | k = 3 |
|---|---|---|---|
| 48 | 1.3e-6 | 3.1e-7 | 2.0e-8 |
| 64 | 6.5e-7 | 1.4e-7 | 1.1e-8 |
| 96 | 4.7e-7 | 1.2e-7 | 2.0e-9 |
| 128 | 2.2e-7 | 5.4e-8 | 1.3e-9 |

These are absolute errors, with |U₀| ≈ 1.2.

**Algebraic decay, about N^{−2}.** gal's radial basis is C² piecewise, so the third derivative of U jumps at element nodes, and global Chebyshev interpolation
converges only algebraically. **This is now the dominant integrator defect, by 4–20× over (a)–(c).** Raising NR will not reach 1e-8.

## Treatment
Do not chase (d) in the stepper. Certify the **interpolated operator L̃(t)** (built from I_N U) and move the difference into the NK constants:
- ‖L − L̃‖ ≤ sup|U − I_N U|·‖∇·‖ + sup|∇Ω̄ − I_N∇Ω̄| enters Z₁ as b·‖L − L̃‖ ≈ 300 × 1e-6 × O(1) ≈ 3e-4, which is negligible.
- It enters Y₀ only at second order.
- Rigorous sup|U − I_N U|: on each gal element both are polynomials (I_N U has degree N, U has degree ≤ p + 1 = 11 plus lift Hermite ≤ 6). The difference
  is a polynomial of degree N on the element, so Ehlich–Zeller on 6N + 1 Lobatto nodes per element, θ and t through the 465 second-order periodic bound.
  Cost: about 20 elements × 6N nodes × (θ, t) grid, minutes.

## Stage-3 build list
1. (d) element-wise EZ for sup|U − I_N U| and its ∇Ω̄ analogue, per k.
2. (a) + (b) per-step rigorous L²_t(X*) defect norm (Taylor + exact Gauss), written into integ3 as a per-step δ_n.
3. (c) padded-product tail per step.
4. Float rounding: γ_k inflation as in certinv2 (56).
