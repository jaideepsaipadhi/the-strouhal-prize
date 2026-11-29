# 609 — Deflated power run (phase + slow pair removed, P⊥ΨP⊥): 0.134, 0.155, 0.126, 0.116 for k=1..4. A rough start collapses in one period, but a second slow piece survives at ~0.9 per period. The slow subspace has dimension > 2, so a one-trajectory DMD is not a complete deflation.

## Setup (defl.py)
- **Deflation subspace:** the phase mode plus the real 2D invariant subspace of the DMD pair μ = 0.870 ± 0.152i (rank-4 DMD of the 601 iterates), G-orthonormalized. P⊥ is applied after every Ψ.
- **Start vector:** random complex coefficients with an e^{−m/12} envelope, white in the radial dofs, so rough in r.

## Result
| k | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| ‖(P⊥ΨP⊥)^k x‖/‖x‖ | 0.134 | 0.155 | 0.126 | 0.116 |

- **k=1:** 87% of the norm is gone after one period. The rough part dissipates, as 530/534's coercive tail predicts.
- **k=1→2:** a transient bump of ×1.16, from non-normal growth of the surviving smooth part.
- **k=2→4:** decay of only 0.81 and then 0.92 per period. **A slow component remains after deflation.** The DMD pair came from a single trajectory (x, Ψx, …), so it captures only the slow directions present in x. The slow space is at least 3–4 dimensional, as 523 also found: "the near-neutral pair is not a simple multiplier", with leakage into the complement.

## What it implies for b
For this start, ‖(I − P⊥ΨP⊥)⁻¹x‖/‖x‖ is roughly 1 + 0.13 + 0.155/(1 − 0.9) ≈ 2.7. That is a sample, not a sup, but it says the remainder is not much worse than the pair itself. A crude combination, with b ≲ (pair ≈ 8.5) × (1 + κ coupling) + (remainder ≈ 3), stays in the **10–20** range, consistent with 523's ≤ 17. No upper bound is established.

## The efficient route to b from here
- **Block Krylov.** Run block Krylov for (I − Ψ) with 3–4 smooth start vectors at once, each a few vectors deep. The slow space is a handful of directions, and single-vector Krylov (597) resolves them one at a time at 16 min per vector.
- **Smooth starts.** Use smooth radial starts (built from low-order radial modes), not white noise, so that no Ψ-applications are wasted on dissipating roughness.
- **Rigorous version.** A slow block computed explicitly, its complement contracting by ε per period (measured here: ≈0.9 at worst after two periods, which is too slow to be useful yet), and Lemma 598 on the complement. This needs a slow block of dimension about 4–6 before ε falls well below 1.
