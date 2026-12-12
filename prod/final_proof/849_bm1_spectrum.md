# 849 — Spectrum of PJ with the bm=1 PC: a cloud that winds around 0, so it can't be deflated

This is starn1.py: Arnoldi on I − PJ with the production J_gal and the bm=1 BLOCKTRI f32 PC, 100 steps (370 s, random start).

| m | #|λ(I−PJ)|>1 | top |λ| |
|---|---|---|
| 25 | 22 | 2.92 |
| 50 | 48 | 2.90 |
| 75 | 72 | 2.81 |
| 100 | 94 | 2.90 |

Compared with bm=0 (top 142, doc 839), the top magnitude has collapsed to 2.9. But the count of Ritz values outside the unit disc still grows almost one for one with m. That is a dense cloud, not a few outliers.

Ritz values of PJ itself (m = 100):
- Re ∈ [−0.59, 2.25] and Im ∈ [−2.90, 2.90].
- 30 of the 100 have Re < 0.
- min |λ| = 0.535.

So the spectrum of PJ surrounds the origin. Consequences:
- No damped Richardson contracts: max|1 − ωλ| ≥ 1.07 for every ω tried (0.1 … 0.5).
- GMRES stalls. This matches 848: 0.90 after 200 iterations.
- Deflating the cloud is impossible at any certifiable rank, because the cloud is the bulk of the spectrum.

The large imaginary parts (±2.9) point at what the PC drops: the k ↔ k±1 coupling through the oscillating part of the base flow. This is the same diagnosis as 839, now quantified for bm=1. A space-time 𝒜 has to keep the harmonic coupling. A block-tridiagonal-in-k factorisation fills the k-Schur complements and does not fit in 6.3 GB. That is the big-machine item.

## Route 3 (Floquet A as 𝒜) on reflection
The Floquet A is an approximate inverse for a *different* discrete problem: the disc + strip time-stepper in cpladj/floqc, not gal. Transferring it, 𝒜 = T·A·T⁺, needs ‖I − T A T⁺ J_gal‖ as well as the coupling increment. The 827 budget (0.195) bounds neither. So route 3 doesn't reuse the existing budget, and it rests on an unwritten transfer map with its own error. Not pursued.

## Status
On this box the true coupled DF_true (846–847) exists both ways. What's missing is an inverse to measure Z₁ against. Every remaining route needs a k-coupled factorisation, so the big machine is now on the critical path for Z₁.
