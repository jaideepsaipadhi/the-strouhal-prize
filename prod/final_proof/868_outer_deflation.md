# 868 — Outer deflation on the two-level 𝒜J: true-J GMRES 9.2e-3 at 60 its

## What is left after the two-level 𝒜 (867, coarse k ≤ 3)
40-step Arnoldi on 𝒜J, true k-coupled J with the phase row on (arnA2.py):

| m | # \|1−λ\| > 1 | # Re λ < 0.05 | min \|λ\| | max \|1−λ\| |
|---|---|---|---|---|
| 10 | 6 | 2 | 0.068 | 6.49 |
| 20 | 14 | 2 | 0.100 | 6.49 |
| 30 | 22 | 4 | 0.112 | 6.49 |
| 40 | 24 | 4 | 0.112 | 6.49 |

- Outliers: one real **λ = −5.49**, which is the coarse correction over-shooting on one direction. CJ is not an exact projector, because the coarse basis is not inside the fine reduced span: E = R.red∘R2.full loses part of each coarse column.
- Further outliers: −0.11; −0.12 ± 0.33i; 0.17 ± 0.32i; 0.55 ± 1.42i; 2.16 ± 0.83i; 2.32 ± 0.40i; 1.24 ± 1.34i; 1.07 ± 1.31i.
- The Re < 0.05 count is **stable** from m = 30 to 40: a finite outlier set, unlike 864.

## Outer deflation
Take the 14 outlier Ritz vectors of 𝒜J (|1−λ| > 1.3, Re λ < 0.05, or |λ| < 0.35), from the *same* operator. Set
  𝒜₃ = Q + 𝒜(I − JQ),  Q = U(UᵀJU)⁻¹Uᵀ,  so I − 𝒜₃J = (I − 𝒜J)(I − QJ).
cond(UᵀJU) = 3.8e8, which is large. The set includes near-null phase-like directions. It works numerically, but a rigorous version will need care here.

## Result (GMRES(60), true J, all k, random b; twolev3d.py)

| 𝒜 | true relative residual @60 |
|---|---|
| deflated per-k PC (863), phase on | 0.655 (@80) |
| two-level k ≤ 2 (866) | 0.147 |
| two-level k ≤ 3 (867) | 0.087 |
| **two-level k ≤ 3 + 14-vector outer deflation** | **9.2e-3** |

The average contraction is about 0.925 per iteration. So a fixed polynomial of degree about 60 gives about 1e-2, and degree about 120 gives about 1e-4: about 25–50 min per 𝒜 application at about 25 s per step.

## Next
- Measure the actual spread left (Arnoldi on 𝒜₃J). That gives the polynomial design and a Z₁ estimate: ‖p(𝒜₃J)‖ by GKL needs transposes of every piece. Jᵀ exists (837). The reduced PC, coarse LU, deflations and transfers all have explicit transposes, but they are not yet coded.
- Memory is at the ceiling (about 6.2 GB). It needs the lean refactor (transfer matrices instead of two Reduced objects) before adding transposes.
