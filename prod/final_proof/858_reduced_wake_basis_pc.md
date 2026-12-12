# 858 — Wake-aligned reduced basis (a378) on the production near field: the orbit fits, and the exact-mean PC helps but does not converge

## 1. The a378 hybrid basis represents the production orbit
a378 maps gal's unknowns linearly as x = Q y. The inner zone (r < r_d = 8) keeps the Fourier band |m| ≤ 96. The outer elements (r ≥ 8) use frozen-scale columns per element: m0 Fourier modes, n Hermite functions in z = 2√r_e sin(θ/2)/(s√ν), and an erf column. Then F_red = QᵀF(Qy) and J_red = QᵀJQ, both exact sub-Galerkin.

Projection of R48M176d (scripts/a378/proj378.py):

| m0 | n | s | N_red | rel. loss | per-k loss (k = 0, 2, 4, …) |
|---|---|---|---|---|---|
| 8 | 20 | 0.7 | 153,908 | 2.5e-3 | 1.3e-4, 6.8e-4, … |
| 8 | 40 | 0.7 | 180,412 | 4.3e-4 | |
| 16 | 40 | 1.2 | **203,330** | **1.5e-6** | 1.7e-6, 3.6e-7, 1.9e-7, 9.5e-8, 2.5e-8, 4e-9 |
| 16 | 40 | 1.8 | 202,566 | 1.2e-5 | |
| 24 | 60 | 1.2 | 250,610 | 2.4e-7 | 8.4e-7, … |

The wake-aware outer basis therefore carries the orbit at 1e-6 to 1e-7 with 2.8× fewer unknowns. In it, the outer angular coupling lives inside about 57–114 columns per radial dof instead of 353 m's. That removes the structural reason for 852–856.

## 2. The PC with exact mean-flow coupling in the outer block
galred's PC (per k: inner Fourier sparse LU + outer banded LU, symmetric block Gauss–Seidel) assembles B_k with |Δm| ≤ RED_BM. That reintroduces the bm truncation. Fix: obtain the outer blocks A22 = WoᴴB_kWo and A12 *exactly* (full mean flow, all m) by distance-2-coloured probing of J₀ (probe22p.py: 19 colours, 1508 probes, ≈ 55 min on two processes).
- J₀ is affine in k off the closure rows. Check: A₃ vs A₁ + 2(A₂ − A₁) off trace rows gives 1.6e-8, which is the f32 storage floor. So only k = 0–3 are stored in full, plus trace rows for k ≥ 4 (merge22.py).
- Galred additions: RED_PROBE_DIR (load the probed blocks), RED_BAND_F32 (cgbtrf band LU), complex64 A21/A12, RED_KSET (build a k-subset; test only).

Memory: outer dim 9,910 per k, band kl = ku = 885. About 0.27 GB of factors per k, but RSS grows about 0.45 GB per k (unexplained fragmentation). The all-k build was OOM-killed at k = 7 three times, so the full PC does not yet fit the 6.3 GB cgroup.

## 3. Quality at k = 5 (J₀ restricted to harmonic 5, GMRES(100), red_pc3.py)

| outer blocks | true relative residual after 100 its |
|---|---|
| bm = 1 (galred default) | 5.7e-1 |
| **probed exact mean** | **1.9e-1** |

There is a real improvement (3×), but it does not converge. The remaining defect is in what is still approximate:
- the inner block and the inner→outer coupling A21 (B at bm = 2);
- the symmetric block Gauss–Seidel split between inner and outer (not an exact block solve);
- f32 factors.

## Status
The wake-aligned basis is the right representation: orbit loss 1.5e-6 at N = 203k. The exact-mean outer block fixes part of the PC, not all of it. Next, in order of cost:
1. Replace SGS by an exact Schur solve on the interface. The coupling A12/A21 only touches the few dofs around r = 8, so the Schur complement is small.
2. A21 by probing too, or by Hermitian structure where it applies.
3. Find the RSS leak, so that all k fit.
