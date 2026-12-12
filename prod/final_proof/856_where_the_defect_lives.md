# 856 — Where the PC defect lives (radially), and the low-rank wake correction is dead

## Radial location of the bad Ritz vectors (top 4 of I − PJ, bm=1)
Energy fraction (u_θ) by radial band:

| | 1–8 | 8–16 | 16–32 | 32–48 |
|---|---|---|---|---|
| |λ| = 2.90 | 0.00 | 0.01 | 0.24 | 0.75 |
| |λ| = 2.56 | 0.00 | 0.01 | 0.37 | 0.63 |
| |λ| = 2.28 | 0.00 | 0.01 | 0.25 | 0.74 |
| |λ| = 1.94 | 0.00 | 0.01 | 0.36 | 0.63 |

Mean vorticity Z₀: the fraction of its energy at |m| > 8 and at |m| > 20, by radius:

| r | 1.5 | 3 | 6 | 12 | 24 | 45 |
|---|---|---|---|---|---|---|
| > 8 | 0 | 0.006 | 0.067 | 0.55 | 0.79 | 0.90 |
| > 20 | 0 | 0 | 0 | 0.002 | 0.079 | 0.31 |

The obstruction is entirely the **far wake inside the near-field disc, r ≈ 16–48**. There the wake is thin in angle, so the mean flow is wide-band in m. For r ≲ 12, a band of |Δm| ≲ 20 captures the mean flow to 2e-3.

## Low-rank correction of bm=1 by the wake part: dead
Δ = J₀(full mean) − J₀(mean |m| ≤ 1). A Gaussian sketch of PΔ with 40 samples gives sketch singular values 4.9 … **4.0** (flat). ‖PΔ‖_F² ≈ 16n, so PΔ is O(1) on a large fraction of the space, not on a low-rank subspace. No Woodbury/deflation repair of the bm=1 PC exists at any affordable rank.

## What this leaves, mathematically
The difficulty is not intrinsic to the problem. It is caused by putting a thin far wake (r = 16–48) into a *polar spectral* near field. Two ways to remove it, not one to compute through it:
1. **Move the near/far cut inward (R ≈ 12–16).** Then the gal disc only sees r ≲ 16, where |Δm| ≲ 20 suffices, and M can drop (the angular resolution needed at r ≤ 16 is much lower than at 48).
   - Rough per-k f32 band LU: nm ≈ 129 × 41 × n² with n ≈ 100: about 0.4 GB per k, **all k about 4–5 GB. Fits.**
   - The wake from R to 100 is handled by the existing W marching solver plus BS (846–847 machinery; it is parameterised by RP and X0W).
   - Cost: a new near-field orbit, and a larger far-field model error at smaller R (perturbation ∝ 1/r, quadratic terms ∝ 1/r²: about 9× larger at R = 16 than at R = 48), which goes into the rigorous Y.
2. **Keep R = 48 but change the near-field basis in the wake sector** (wake-aligned coordinates). This is a new discretisation, so it is out of scope.

Route 1 is a re-run of the pipeline at a smaller disc. It trades the PC memory wall for a closure-accuracy question at R ≈ 16. That closure-accuracy question is checkable from existing data: the exterior-model residual at r = 16 in the current R = 48 orbit.
