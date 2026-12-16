# 881 — True harmonic coupling on |k| ≤ 2: ‖I − PJ‖_{H¹} ≈ 17.9, and the mechanism behind it

## Setup
- **Build:** OPENBLAS 1 thread (see 880), ORTH_BLOCKS on, exact blocks (rows and A11/A21) at k = 0, 1, 2.
- **Per-k sanity checks pass:** random-vector ‖(I − PJ₀)u‖ is 1.4e-6 at k = 0, 1.7e-6 at k = 1 and 4.3e-7 at k = 2.
- **Measured operator:** the true J at the orbit, with vectors restricted to |k| ≤ 2 and Ω dropped.

## Results
| P | ‖I − PJ‖_{H¹} on k ≤ 2 |
|---|---|
| block-diagonal exact-mean P | 17.86 (power iteration, 6 its) |
| block Gauss–Seidel (k = 0,2 first, then k = 1 with coupling) | 6.54 |

The top singular values of I − PJ (6-vector subspace iteration) are 18.02, 15.64, 2.55, 2.14, 2.00, 1.86. Two directions dominate, but at least six exceed 1.

## Mechanism (decomposition on the worst vector)
- The worst input lives at k = 0 (0.19) and k = 2 (0.07), and the defect output lives at k = 1 (2.68).
- Inputs at k = 0 and at k = 2 each give about 9 (input k = 1 gives 0.04). So the defect is P₁ C₁: coupling through the orbit's first harmonic into k = 1, amplified by A₁⁻¹.
- The time-mean k = 1 block is close to singular (the mean flow is marginally stable at the shedding frequency, i.e. the RZIF property). Its inverse amplifies whatever the coupling feeds in.
- Overlap of the worst vector with ∂_θ x is 6e-3, so this is not the phase mode.

## Why block Gauss–Seidel is not enough
With M = A₁⁻¹ C₁ A₀₂⁻¹ C₂, the GS defect depends on u₁ only and equals (M u₁, −A₀₂⁻¹C₂ u₁). Arnoldi on M gives spectral radius ≈ 1.65, with |λ| ≈ 1.6–1.7 and 1.2–1.3, and the operator is strongly non-normal. Neumann series and GS sweeps on the k = 1 Schur complement S₁ = A₁(I − M) therefore diverge.

## Consequence
Within |k| ≤ 2 the k = 1 sector needs a genuinely coupled inverse, i.e. S₁ treated exactly (I − M is invertible, but M is not small). Options, none done yet:
1. A fixed GMRES polynomial in PJ, giving 𝒜 = p(PJ)P. This is linear, so it is admissible for NK, but bounding ‖q(PJ)‖ is expensive.
2. Assemble S₁ explicitly in the k = 1 W-space. That is dense, 19,367² complex, about 3 GB in c64: borderline but possible with an mmap.
3. A coupled LU over the low k (k ≤ 2, dim 58k): does not fit.
