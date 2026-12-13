# 867 — Coarse space to k ≤ 3; deflating Ritz vectors from the phase-off operator hurts

Same two-level 𝒜 as 866. The coarse space is raised to harmonics k ≤ 3: **14,252 coarse dofs** + border. J_c is assembled sparse (probeJc3.py: 19 colours × 100 = 1,900 probes, about 50 min on two processes), and a sparse LU (splu) has 18.2M nnz. The lil assembly matrix must be freed before the solve, or the process hits the 6.3 GB cgroup.

GMRES(60) on the true k-coupled, phase-bordered J, all k, random b (twolev3.py):

| coarse | extra deflation | true relative residual @60 |
|---|---|---|
| k ≤ 2 (866) | — | 0.147 |
| k ≤ 3 | + Ritz pair λ ≈ 0.096 ± 0.295i from 864's Arnoldi | **0.602** (worse) |
| **k ≤ 3** | — | **0.087** |

- Going to k ≤ 3 helps, as 866's harmonic profile of the slow modes predicted (7% of their energy at k = 3).
- The 864 Ritz pair came from an Arnoldi run with the phase row **off**, i.e. a different operator. Adding it to the Q-deflation makes UᵀJU badly conditioned and spoils 𝒜. **Lesson:** deflation vectors must come from the operator actually being preconditioned. The 20 J₀ vectors are harmless, but they should also be regenerated with the phase row on.

Peak RSS is about 6.1–6.2 GB, at the cgroup ceiling. The R2 (coarse) and R (fine) galred objects both hold a gal Core plus basis groups. A leaner 𝒜 should store only the transfer data, not two full Reduced objects.

Next:
1. Arnoldi on the two-level 𝒜J (phase row on) to see what is left.
2. Regenerate the deflation from that.
3. Fixed polynomial (861) on the remaining spread.
4. Z₁.
