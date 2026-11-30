# 619 — Row-B advection speed (OSU=0.85) does not change the defect (3.01% → 2.99%). After the dipole and time-centring fixes, the ~3% phase defect is a floor of the coupled-strip representation of the closure, not a fixable bug in any single row.

## Test
integ9c now takes OSU (speed factor in the Oseen row B): λ → OSU·λ in the diagonal and in the m±1 terms, and the ω_t mass term is divided by OSU. OSU=1 reproduces the old binary, which is kept as integ9c.bak618.

| variant (TC=1, DIP=−1) | defect |
|---|---|
| OSU=1 | 3.01% |
| OSU=0.85 (wake-average speed) | 2.99% |

## What the 3% is
- The phase test checks Ψ_coupled φ = φ, where φ = ∂ₜx̄ and x̄ is the **gal** orbit with its own closure (rows A/B + g, self-consistent against W; 527: interface mismatch 4e-5).
- The exact linearization of gal's F maps φ to itself. So the defect measures ‖(DΦ_coupled − DΦ_gal)φ‖. The strip/conveyor/history exterior is an approximation of dg/dx. **That is exactly the model-error item in Z₁**, and it is legitimate to charge it there.
- Sources found and removed so far:
  - street dipole (615): −17%;
  - half-step coupling lag (617): −20%.
- No effect: X1, KH bookkeeping (mean removal is required), DOV, strip width, strip-fed row B, row-B speed.
- Small effect: strip resolution (SH=0.125, about −10%).

## Budget (η = 0.02, proxies)
- Weighted defect 4.3% (617). With SH=0.125 it is expected at about 3.9%.
- At b ≈ 10.5: Z₁ ≈ 0.47, so (1 − Z₁)² ≈ 0.28, against 2Y₀bZ₂ ≈ 0.04. That is **about 7× margin.** At b = 15 it is about 2×.

## Where this leaves the programme
Model accuracy is now adequate if b ≈ 10–12 holds. The binding items return to rigour:
1. b as a sup over the complement, not one start (613). A few more starts are needed, or the a-priori weighted conjugation estimate of 449.
2. The proxy-to-rigorous conversions listed in 527.
