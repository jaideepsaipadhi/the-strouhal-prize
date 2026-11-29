# 593 — Periodic-exterior map Ψ (the Schur complement of 592) implemented. From a zero exterior it rebuilds the phase mode's periodic wake: 3.3% defect after 8 sweeps, still converging.

## Implementation (couple_abc, PERX=1)
- **Strip periodicity:** each Picard sweep restarts the strip from the previous sweep's final strip state, z₀ ← z(T).
- **Far wake:** the conveyor history is the analytic sum of the last period's emission record (one parcel per substep, at x1=100) shifted by kT, k=1…180:
  q_hist,m(t) = (1/π v0p) Σ_j Σ_k g_j (R/x_jk)^m/(2m), with x_jk = x_e + U(t − s_j + kT).
- **Zero net shed circulation:** the record is made mean-free, g ← g − ḡ. This is the 592 lemma; without it, the m=1 history sum diverges logarithmically. It did: the first attempt blew up at sweep 4, |Q| 1.4 → 8.4.
- Ψ(x_d) is the disc state after one period. S = I − Ψ acts on the disc space only.

## Phase-mode test (MM=64, disc starts at the exact ∂_t x̄(0), exterior starts empty)
| sweep | |dQ|/|Q| | |dA0| | strip circ |
|---|---|---|---|
| 0 | 1.0 | 0.18 | −0.59 |
| 3 | 3.8e-2 | 4.0e-2 | −1.06 |
| 5 | 0.17 | 5.3e-2 | −1.19 |
| 7 | 9.9e-3 | 8.6e-3 | −1.20 |

The strip circulation approaches the value of the true phase-mode exterior (−1.20, 588/589).

After 8 sweeps the defect is **0.033 / 0.026 / 0.022 / 0.042 / 0.047** on r<10/20/30/40/48, and Rayleigh μ = 1.0145. With the exact (W-based) initial exterior it was 0.019 (589).

So Ψ rebuilds the periodic wake from nothing and lands within ~3% of the exact eigenvector. The convergence rate is slower than for the fixed-exterior map, ~0.4–0.6 per sweep, because the strip takes ~4 periods to fill.

## Cost and next
One Ψ application takes ~10–12 sweeps × 78 s ≈ 15 min. Disc-only Arnoldi/GMRES on Ψ now has no exterior essential spectrum. The levers are:
- Anderson acceleration of the sweep fixed point;
- warm-starting the strip and emission record across Krylov vectors (Ψ is linear, so the previous vectors' periodic exteriors can be combined linearly as a predictor);
- then ~15 disc-only vectors for μ_a and b.
