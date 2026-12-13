# 865 — Coupled low-k PC: the coupling blocks are cheap to get, but the coupled factor is not

## Coupling blocks
probeC.py obtains C^(j) (j = ±1, ±2) in the reduced basis exactly:
- base = c_j only, input at harmonic 0, read outputs at harmonics j;
- this is pure coupling, k-independent, all four j in one probe;
- distance-2 radial colouring: 19 colours × ≤ 193 columns per dof ≈ 3,670 probes ≈ 110 min on two processes, about 2.5 GB of storage.

It ran to about 400 probes at the predicted rate. **I stopped it**, because the step after it does not fit (below).

## Why the coupled solve does not fit
The low-k block system (harmonics −2..2, or equivalently 0..2 with conjugates) is block-pentadiagonal in k. There are 5 blocks of 19,367 complex unknowns: 97k unknowns, with each block banded radially (outer kl ≈ 885) and the coupling blocks having the same radial reach.
- **Direct.** Ordering by radial dof, then harmonic, gives an effective band ≈ 5 × (885 + inner) ≈ 4.5k, so the LU is about 97k × 13.5k × 16 B ≈ **21 GB**. Nested dissection would not do much better, because the structure is 1D in r with dense 5 × 57–193 column blocks per dof.
- **Iterative (per-k factors + Krylov over the coupling).** That is exactly the stalled GMRES of 863/864: I + D⁻¹C has the growing near-zero set (Floquet / slow wake transients).

## Where this leaves 𝒜 for Z₁ on this box
Everything in 858–864 converges to one statement. **The true near-field Jacobian's inverse carries the slow transient (Floquet) directions, which only a k-coupled factorisation or a time-domain propagator represents.** This box has
- no memory for the former (≈ 21 GB for k ≤ 2), and
- an exterior-closure memory problem for the latter (851).

What the work did establish:
- The wake-aligned reduced basis (N = 203k, orbit loss 1.5e-6) plus probed exact-mean blocks plus interface Schur gives an excellent *per-harmonic* PC (1e-6 in 100 its) that fits in 2.9 GB.
- The k-coupling blocks are obtainable in about 2 h.
- So on a **≥ 32 GB machine**, the k ≤ 2 coupled band LU (about 21 GB) plus per-k blocks for k ≥ 3 is a complete, concrete 𝒜 recipe, with every ingredient already coded (galred + probe scripts). Its quality is predicted by Lemma A's cascade: the uncoupled k ≥ 3 harmonics are non-resonant.

That is the precise hardware ask, replacing 853's (≥ 128 GB brute force): about 32 GB.
