# 504 — W accuracy from its own spectral tails (Kw1); refinement run died

## Refinement attempt
Prep at ND = NDL = 28, NE = 56 (67 s), then w_s3 with the same Kg0/Kw0 inputs as Kw1. It ran 2.5 h with RSS up to 3.8 GB and never printed outer 0, then exited without output, almost certainly OOM-killed. The street LU systems (one per harmonic, dimension 2·ns·ne) are the cost. W cannot be h-refined as it stands.

## Spectral-tail diagnostic (wtail.py → 504_wtail_Kw1.txt)
For each finite s-domain, the Chebyshev coefficients in s and in η were taken for every field. The tail is the largest of the last 3 coefficients. Absolute values on the near domains:

| field | x 60–100: max / s-tail / η-tail | 100–150 | 150–250 |
|---|---|---|---|
| Wv (mean vorticity variable) | 3 / **5e-4** / 5e-5 | 4 / **7e-4** / 1e-5 | 4 / **1e-3** / 4e-5 |
| phi (mean stream) | 0.7 / 3e-6 / 9e-8 | 0.8 / 4e-6 / 2e-8 | 0.8 / 1e-5 / 7e-8 |
| a1 (k = 1 vorticity) | 4e-2 / 2e-6 / 9e-7 | 2e-2 / 3e-6 / 7e-7 | 1e-2 / 3e-6 / 3e-6 |
| a2…a6 | ≤ 9e-3 / ≤ 6e-7 / ≤ 5e-7 | ≤ 1e-6 | ≤ 1e-6 |
| ps1 (k = 1 stream envelope) | 0.2 / 6e-5 / 3e-6 | 0.1 / 2e-5 / 2e-5 | 7e-2 / **7e-3** / 5e-5 |
| ps3, ps5 | 2e-3 / 8e-6 | 2e-4 / 3e-5 | 4e-4 / **1e-4** |

## Reading
- **The street vorticity is well resolved:** the a_k tails are at most about 3e-6.
- **The mean vorticity Wv is the weakest variable on 60 < x < 250.** Its s-tail is 5e-4 to 1e-3 absolute (2–3e-4 relative), roughly 10× worse than gal's interior after refinement. In s, Wv needs about 1.5× the nodes (ND 20 → ~30) to reach 1e-5.
- **The streamfunction envelopes ps_k lose resolution from x ≈ 150 on** (ps1 at 10% of its maximum on [150, 250]). That is in s, and is consistent with the irrotational far part (~e^{−k|y|}) and the Dirichlet lateral data, not with the vorticity.
- Beyond x ≈ 250 the higher harmonics are at noise level relative to their own (tiny) size. That is harmless in absolute terms.
- **So W is not at 1e-2 where it matters; it is at about 1e-4 (mean field) to 1e-5 (street).** The 1% from 473 was a sensitivity of *derived* quantities to the η-map, not this truncation level.

## What it implies
1. W's accuracy target is about 10× in the mean field only. The mean solve (`solve_mean`) is a separate real Newton system, much cheaper than the street LUs. So **refine s for the mean alone**, or run the mean on a finer s-grid and interpolate it into the street solves, which only need it as coefficients (u0, v0, w0x, w0y). That avoids the street-LU blow-up.
2. ps_k beyond x ≈ 150 needs either more s-resolution or a better lateral closure. It enters the velocity that the street and mean see, so check its effect on a_k before refining.
3. A real residual estimate (strong equations at off-node points, as yest.py does for gal) is still needed for Y. The tails here say where to look first.
