# 885 — Exact per-k blocks extended to every harmonic k = 0…10

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

## Data
- Exact pressure rows at k = 3, 4: rowT34.py, 1,240 adjoints.
- Exact inner A11/A21 at k = 3, 4: probeA11k.py, ~2 h each.
- Naive affine extrapolation from k = 1, 2 fails at k = 3: per-k check 18.2. The rows differ by parity class: odd and even k sit in different symmetric subspaces, so 878's "rows affine in k" holds only within a parity class.
- Fix: rows and A11/A21 for k ≥ 5 are extrapolated linearly in k *within the parity class* (odd from k = 1, 3; even from k = 2, 4). Implemented in galred.py `pick()` plus the A11_k/A21f_k files 05–10. Merged row store: probe/prows1234_p*.pkl.

## Per-harmonic checks ‖(I − P J₀)u‖_{H¹}, random u

| k | data | result |
|---|---|---|
| 0 | exact | 1.4e-6 |
| 1 | exact | 1.7e-6 |
| 2 | exact | 4.3e-7 |
| 3 | exact | 3.9e-7 |
| 4 | exact | 4.6e-7 |
| 5 | parity-extrapolated | 8.4e-3 |
| 10 | parity-extrapolated | 6.4e-3 |

(Gal space S = '6,10,…' has K = 10.)

## Coupled low-k result (884)
Bordered |k| ≤ 2: ‖E¹⁶‖ = 0.0851, where E = I − P_b DF and 𝒜₁₆ = Σ_{j<16} E^j P_b.

## Blocker for the all-k coupled measurement: disk, not math
- Each exact block needs a dense c64 inner LU (0.7 GB, mmap'd) plus a band LU (~0.5 GB).
- 11 harmonics need about 13 GB. The box has 4 GB of free disk and 6.3 GB of RAM.
