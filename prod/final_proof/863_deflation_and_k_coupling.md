# 863 — Deflating the Re λ < 0 Ritz pairs: the time-mean problem is solved fast; the k-coupling is now the whole remaining defect

## Two-level 𝒜
U is the set of Ritz vectors of P·J₀ with Re λ < 0.05 or |λ| < 0.25, per harmonic from 40-step Arnoldi (defl2.py). Per k: 4, 6, 2, 2, 0, 2, 0, 2, 0, 2, 0, so **20 vectors in total** (k = 0, 1 include the phase-direction pair).

Take Q = U (UᵀJU)⁻¹ Uᵀ and
  𝒜 = Q + P − Q J P, so that I − 𝒜J = (I − QJ)(I − PJ).
If U is invariant for PJ, the deflated eigenvalues are sent to 1 in 𝒜J and the rest are unchanged. 𝒜 is linear and costs one extra J per application.

## Results (all 11 harmonics, GMRES(80), random b)

| operator | PC | true relative residual |
|---|---|---|
| J₀ (time-mean) | P | 1.4e-1 (860) |
| J₀ | **deflated 𝒜** | **1.2e-3** |
| **J (k-coupled, true near-field Jacobian)** | deflated 𝒜 (U, Q built with J) | **7.3e-1** |

- On the time-mean problem, deflating 20 vectors takes GMRES from 0.975 per iteration to about 0.92: the 265° wrap is gone.
- On the true Jacobian it is back near stagnation. **The harmonic coupling J − J₀ (through c₁ = 0.4, c₂ = 0.08, …) is now the dominant defect.**

## Why (mechanism, consistent with 832 Lemma 1 and the Floquet data)
J₀⁻¹ is the inverse of a *time-independent* operator. It carries no Floquet transient structure. The true J⁻¹ has the large singular values of the periodic orbit's linearisation (the Floquet σ's 666, 328, …), which live at low k and are created by the k ↔ k±1 coupling through c₁. A k-diagonal 𝒜 can't represent them, however good each block is. This is exactly what 852 measured (k-coupling part 0.2–0.8 of P(J − J₀) on the worst vectors, before deflation and mean-flow fixes) and what 839 predicted.

## What's needed next
A PC that keeps the **k-coupling at low k**. By Lemma A's cascade, high k is non-resonant and c_k decays about 4× per k.
- Block-tridiagonal in k for k = 0..k_c (k_c ≈ 2–3), with the coupling blocks C_{k,k±1} = Wᴴ(∂J/∂c₁ terms)W probed in the reduced basis, like A22 (858). Then k-diagonal blocks above k_c.
- Size: k_c = 2 gives 3 coupled blocks of 19,367 (5 complex harmonics with conjugates folded) → about 58k unknowns, block-tridiagonal in k with banded radial structure.
- Factor by block LU in k (one fill-in Schur per level, banded like A22). Memory is roughly 3 × 0.55 GB plus fill, so it fits next to the k ≥ 3 blocks if the band files are reused.

Probing cost: C_{k,k+1} for k = 0..2 needs probes with input at harmonic k and output at k ± 1. The same coloured probes as 858 give all couplings at once, because jac_array with the full c returns every k′ for an input at one k. So that is about 1,500 probes ≈ 55 min on two processes.
