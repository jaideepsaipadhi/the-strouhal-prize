# 750 — Worst direction of the deflated map in a physical norm: an m=0 outer-edge transient, not coordinates

Scripts: `scripts/a412/nkwpow.py` (power iteration on Mᵀ M, M = D (QE)² D⁻¹), `nksplit.py` (block split of the top vector).
Logs `/tmp/nkw*.log`, `/tmp/nks.log`; top vector `/tmp/nkw_x.npy`.

Norm D on the extended state, built up in stages; ‖(QE)²‖ after 2 power iterations (lower bounds, monotone):

| D | ‖D(QE)²D⁻¹‖ ≥ | output dominated by |
|---|---|---|
| Euclidean (748) | 1.2e4 | GK |
| F × 0.05 | 1.2e4 | GK (1.2e4) |
| + GK × 1/(2π·48·√165) = 2.6e-4 | 647 | z0 (620) |
| + Y in enstrophy (per-m Cholesky), z0 × √(cell)=0.25 | 454 | Y (450) |
| + Y in enstrophy + 0.1·energy (β=0.1) | 246 | Y (245) |

Readings.
1. The GK record was the 748 culprit: it is a circulation sampled at 165 times in absolute units, read from Y with a
   factor ~2πR. Weighting it by the inverse of that feed (it re-enters as u_R = GK/(2πR)) removes ×20.
2. The vorticity-only norm has near-null directions at m = 0, 1, 2 (smallest Gram eigenvalues 1.4e-3, 4e-4, 2e-3:
   near-harmonic ψ). Adding 0.1·energy lifts them to ~1e-2 and halves the gain. So the right Y norm is enstrophy + βE.
3. The remaining 246 is genuine Y→Y. Split of the top vector: Y-only input → 190 (gain 217); F-only → 55 (raw F still
   slightly under-weighted); z0-only → 7. The Y part of the top vector is **real m = 0** (norm share 0.81 of 0.87),
   peaked at the coefficient just inside the pivot, i.e. the outer edge r → 48. Everything else is ≤ 0.24.
4. It is a non-normal transient: no Floquet multiplier above 1.68 exists, and generic vectors (749) see 1.46 at k=2.
   The path is m=0 edge ψ → m=0 edge solver (u interpolated at the edge, Dirichlet u_R) → A0 / forcing F → Y. This is
   the same mean-flow edge channel that gave the velocity-norm one-step gain 14.4 in 740; the enstrophy norm hid it
   in the disc-only study because the disc-only map had zero tables (no edge solver).

Consequence. A uniform norm will not make QE a contraction quickly while this channel is in the Neumann sum. The
channel is small: real m=0 has 344 dofs plus the 1D edge solver. The fix is block elimination: treat
(Y_{m=0}, F, GK) exactly (dense solve of a ~ 344 + 164·Nr + 165 system per Newton step, built from 344+ matvecs once,
or from the 1D solver's own matrices), and run the Neumann series only on the complement (m ≥ 1, z0, emg, Qtab),
where generic decay is 0.81/period and no transient has been seen.

Next: measure ‖(QE)²‖ restricted to the complement (zero the m=0/F/GK inputs and outputs) to confirm the transient
lives only in that channel.
