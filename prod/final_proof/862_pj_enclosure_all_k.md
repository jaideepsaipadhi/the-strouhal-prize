# 862 — Spectral picture of P·J₀ over all harmonics (reduced exact-mean PC), and the speed of the PC

## Speed (prof.py)
| op | time |
|---|---|
| R.full | 0.21 s |
| R.red∘full | 0.39 s |
| gal jac_action | 2.09 s |
| R.Jv | 2.3 s |
| pc_apply (all k) | 7.6 s |

pc_apply is dominated by the 11 band solves at about 0.26 s each, plus page-cache misses on the 4.2 GB of band files. Changes:
- one band solve per k instead of two: Z = A_PP⁻¹A_PS precomputed at load (RED_PRE_Z);
- optional page retention (RED_MMAP_KEEP);
- harmonic skipping, for diagnostics only (RED_SKIP_TOL). The reduced space is not exactly k-separable: red∘full leaks about 1e-6 relative into other harmonics, so skipping is not used in any 𝒜.

That gives about 10 s per (PC + J) step with all k active.

## Ritz values of P·J₀ per harmonic (40-step Arnoldi each, defl.py; ritz_kk.npy)
| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| min |λ| | 0.20 | **0.018** | 0.31 | 0.30 | 0.32 | 0.32 | 0.32 | 0.33 | 0.32 | 0.33 | 0.33 |
| max |1−λ| | 1.06 | 2.02 | 1.44 | 1.49 | 1.49 | 1.37 | 1.31 | 1.51 | 1.14 | 1.64 | 0.99 |
| # Re λ < 0 | 0 | 2 | 2 | 2 | 0 | 2 | 0 | 2 | 0 | 2 | 0 |

- At k = 1 the 0.018 eigenvalue is the time-translation (phase) direction. It is near-null in J₀, and the Ω column plus the phase row border it in the true problem.
- Union of the rest (439 values): Re ∈ [−0.47, 1.47], |Im| ≤ 1.46, min |λ| = 0.14.
- **The set does not surround 0**: the largest empty angular sector is 95°, centred on the negative real axis.
- But 12 values have Re λ < 0 (angles ±90°–133°, |λ| 0.3–1.5), so no ellipse encloses the set while excluding 0.

## What this means for 𝒜 = q(PJ)P
- Polynomial contraction is possible, because 0 lies outside the set and can be reached from ∞ through the 95° gap. The rate is set by a region that wraps about 265° around 0, so it is slow.
- This matches the all-k GMRES (0.14 at 80 its, about 0.975 per iteration). It means degree about 140–180 for p(PJ) ≲ 1e-2, i.e. about 25–30 min per 𝒜 application at 10 s per step.
- q must be a *fixed* polynomial, not the vector-dependent GMRES one. Take the harmonic Ritz values from one Arnoldi run as the roots of p (Loe–Morgan GMRES polynomial, Leja-ordered) so that 𝒜 is linear.
- Z₁ = ‖p(PJ)‖ by GKL needs p(PJ)ᵀ, which needs **Pᵀ** of the reduced PC. That is not written yet: the blocks are explicit (A11, A12, A21, A22, Schur), so it is mechanical. Jᵀ exists (837).

## Budget on this box
Per GKL step: 2 × d × 10 s ≈ 1 h at d = 150. A 10-step Z₁ estimate is about 10 h. Then the same again with the k-coupled J and with Γ (Γ costs about 18 min per application). That is feasible over a couple of days on this box.

A faster 𝒜 needs the k-coupling inside the PC, or deflation of the Re λ < 0 pairs, which are few (≤ 2 per k in these 40-step runs). Removing them would open the sector from 95° to most of the left half-plane, and the polynomial degree drops sharply. **That deflation is the next mathematical lever:** about 12–22 vectors in total, rank-small Woodbury.
