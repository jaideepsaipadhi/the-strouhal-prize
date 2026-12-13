# 864 — Spectrum of 𝒜·J for the true (k-coupled) Jacobian with the deflated time-mean PC

60-step Arnoldi on 𝒜J (𝒜 = 863's two-level PC: reduced exact-mean P plus 20 deflated J₀ directions), with J the k-coupled near-field Jacobian (arnJ.py, about 13 s per step):

| m | # \|1−λ\| > 1 | # \|λ\| < 0.3 | # Re λ < 0 | min \|λ\| | max \|1−λ\| |
|---|---|---|---|---|---|
| 15 | 12 | 0 | 2 | 0.34 | 1.41 |
| 30 | 20 | 1 | 2 | 0.13 | 1.50 |
| 45 | 28 | 2 | 2 | 0.016 | 1.49 |
| 60 | 36 | 2 | 2 | 0.050 | 1.49 |

The smallest Ritz values are 0.050, 0.105, 0.096 ± 0.295i, −0.194 ± 0.265i, 0.185 ± 0.468i, …
- So the k-coupling creates new near-zero and Re < 0 eigenvalues: the transient/Floquet directions.
- The bulk of the spectrum stays in |1 − λ| ≲ 1.5.

Deflating those 8 Ritz vectors on top (36 vectors in total, deflgmJ2.py) gives GMRES(80) on J: **0.73 → 0.54**. That is only modest. The near-zero set is not exhausted by 60 Arnoldi steps: each step through the coupled problem uncovers more slow directions, consistent with the Floquet spectrum (σ's 666/328/283/152/89 plus a tail).

## Assessment
Deflating Krylov outliers works on the time-mean problem (863), but not on the coupled one at affordable rank. The principled fix stands (863): **put the low-k harmonic coupling inside the PC.** The cheapest exact route to the coupling blocks:
- C_{k,k′} = (J with base c_j only) − (J with base 0) applied between harmonics. This is a pure product operator in the reduced basis.
- It can be probed like A22, but it needs all reduced columns (inner Fourier band + outer), for input harmonics k′ = 0, 1, 2 (conjugate symmetry gives the negative ones). That is about 3 × (1,508 outer + about 3,700 inner) ≈ 15k probes ≈ 7 h on two processes.
- Or assemble it analytically from the θ-pointwise product structure (fields of columns × c_j × tests), which avoids probing. That's new code.
