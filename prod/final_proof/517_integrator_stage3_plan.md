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

## Revision (same day): no Z₁ transfer needed
In collocation the stepper uses U only at the Chebyshev nodes. So the **true** defect, ṽ_t − L(t)ṽ with the true piecewise-polynomial U, can be evaluated
directly at off-node quadrature points, and it automatically contains the interpolation mismatch. L̃ and the Z₁ transfer are unnecessary.

The radial L² norm is exact with Gauss quadrature per cell, in ξ, on the union of gal element boundaries and lift nodes: 142 cells on [1, 15]. The integrand is
polynomial in ξ on each cell, of degree ≈ 2(N + 22) + 3, so about 72 points per cell.

**Cost problem.** integ4.py implements this, but sampling the true U at 2272 radii × 640 θ takes about 70 min, at the sampler's rate of about 350 points/s. That was too slow, so I
stopped it. Two fixes:
- sample U on ≥ 257 θ and pad spectrally, since U's angular content is ≤ ~128;
- vectorise the gal/lift evaluation per cell.

Both are mechanical.

**Size, from the measured sup.** |(U − I_N U)·∇w| / |w_t| ≲ sup|U − I_N U| / |U| ≈ 1e-6 at NR 48 (2e-7 at NR 128), plus the analogous ∇Ω̄ term. So the true defect is
**about 1e-6 relative, dominated by the background interpolation**. It is 20× above the SDC floor, but comfortably adequate: Y₀ and b need only about 10% relative accuracy,
and the propagated error over a period is ≲ T·ρ-sum·δ ≈ 1e-4 relative.

## First true-defect measurement (integ4.py, spectral background, coherent wall derivative)
integ4 now evaluates gal + base + lift **exactly per angular mode** from the coefficients, with no point sampling: 4 s instead of 70 min. The wall row of ṽ_t is the
derivative of the BC-determined wall vorticity, not the Lobatto node derivative. The node-derivative version gave a spurious defect of order 1.

| NR | relative L²(step) defect, true U | with interpolated U |
|---|---|---|
| 48 | 7.2e-3 | 7.2e-3 |
| 80 | 4.8e-4 | 4.8e-4 |

(settled run of 150 steps, H 0.04, M 5, K 10, NT 384, 142 radial cells, QC 8, QS 4–6, NTP 1024)

**Reading.**
- **The true and interpolated U agree to 3 digits.** So (d), the background interpolation, is *not* the issue at this level, and the 517 table's estimate stands for later.
- **The dominant defect is the off-node spatial truncation of the collocation solution itself.** Collocation enforces the PDE only at the 49 nodes, and between nodes the residual
  is the radial truncation error. integ2/3's 1e-7 was a **nodal** defect, which misses this entirely. **Correction to 489/516: "stage 2 closed at 1e-7" was a nodal
  statement. The true defect at NR 48 is 7e-3.**
- **The rate is about ×15 per 32 extra nodes,** which extrapolates to NR ≈ 150 for 1e-6 and NR ≈ 180 for 1e-7. The dense Chebyshev cost grows like NR², so
  1.2 s/step becomes about 12 s/step at NR 150, about 80 min per period-column. At 9.4e3 period-runs (488) that is infeasible.
- **Design consequence.** The integrator should use **gal's own radial element basis**, C² piecewise degree 10 on the graded mesh, instead of one global Chebyshev
  expansion on [1, 15]. gal's mesh already resolves the orbit, and its operators are banded, so cost is linear in the number of elements. It also makes the background
  exactly representable, which kills (d) by construction.
