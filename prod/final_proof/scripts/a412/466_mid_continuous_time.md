# 466 — Mid-field slow space uniform in continuous time: rank 36

## Killed: the time-uniform magnitude comparison (midunif.py)

Bound |⟨u_w·∇Ω(t), w⟩| ≤ ½∫ g(a|u_w|² + |w|²/a), with g = sup_t|∇Ω|. This gives one symmetric operator for all t, so no phase union would be needed.

The count is far too large: 502, 297, 213, 148, **117** and 130 for a = 0.1, 0.2, 0.3, 0.5, 1 and 2. Throwing away the sign of ∇Ω·u_w costs about 3× against the signed phase-union space (40). Dead.

## The method that works: an exact trig-matrix in t (midharm.py)

∇Ω and U_x are trig polynomials of degree K = 10 in t. So the comparison matrix is exactly

c_t = C₀ + Σ_{k≥1} 2 Re(C_k e^{ikt}),

with C_k assembled from the k-th harmonic fields. The earlier version sampled 8 phases, which aliases harmonics k ≥ 4. Now the harmonics come straight from the sampler.

Fix P, the span of the top-R singular vectors of the union of slow spaces over NT phases, and let Q be its complement. Weyl's inequality plus the mean value theorem give

min_t λ_min(Q c_t Q) ≥ min_j λ_min(Q c_{t_j} Q) − (π/NT) Σ_k 2k ‖Q C_k Q‖₂.

## Results

Setup: b = 14, X1 = 97, ξ ≤ 3, 1459 Neumann modes, NT = 256. The per-phase count is 16 at every phase.

| rank R | grid min | Lipschitz sum | continuous-t bound |
|---|---|---|---|
| 36 | 0.0133 | 0.204 | **0.0108** ✓ |
| 40 | 0.0143 | 0.192 | 0.0120 ✓ |
| 48 | 0.0151 | 0.181 | 0.0128 ✓ |

The threshold is δ_mid = 0.01. At NT = 64, rank 64 only reached 0.0099, so the phase density matters.

**Mid-field slow rank = 36, valid for every t**, not just at sampled phases.

## Still open for the mid field

1. Rigorous field enclosures. The quadrature currently uses fields sampled on an h = 0.25 midpoint grid. The rigorous version needs either per-cell polynomial and trig representations (as in 465), or a quadrature remainder bounded through field derivatives.
2. The rigorous high-ξ tail. The Biot–Savart gain argument from 462 has to be redone with the same Young bookkeeping as 464.
