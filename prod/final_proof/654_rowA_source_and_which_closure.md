# 654 — gal_bc row A has no exterior-vorticity source for k≠0; deficit share of that source at Re=50, R=48; which closure does b use?

## Code fact (re-confirmed from gal_bc.py, as found in 224 for Re65)
Closure.rows: A = Rψ_r + |m|ψ, with a source only for k = 0. For k ≠ 0 the exterior ψ is taken as harmonic: the
Biot–Savart return of exterior vorticity (the S operator of 224) is absent from the closure's linearization.
The frozen correction g (gA, gB) supplies it only at the orbit (nonlinear residual level, F_A ≈ 4e-5), not in DF.

## 224's operator at Re=50 (gal_dtn_k1, ν=0.04, R=48, Ω=0.38316, D=1.36, M=40; s50.py)
| k | ‖S_deficit‖ | ‖S_free‖ | ‖S_def − S_free‖ | relative |
|---|---|---|---|---|
| 1 | 106.3 | 114.9 | 10.6 | 9.2% |
| 2 | 53.9 | 59.6 | 8.9 | 14.9% |
| 3 | 36.7 | 40.3 | 7.1 | 17.6% |
(ring-coefficient 2-norms; row A's own diagonal is R·∂_r + |m| ~ O(R) per mode.)
This similarity-wake model gives the same picture as 651 (deficit share ~10–18%, growing with k).

## Which closure enters b? — must be settled before 650–653 are used
- If b is measured on gal's Jacobian with gal_bc closure, then the linearization misses ALL of S (≈100–115 in these
  units for k=1), not just the 9% deficit part. Then 650–652's "defect" numbers understate the Z₁ term.
- If b is measured on the closed coupled model (couple_abc: disc + strip with the DIP street dipole and TC drive,
  slow pair μ ≈ 0.88 ± 0.16i, block-Krylov 1/σ_min 3.35 … 8.95), the exterior vorticity is in the strip, and the
  far-field defect is the measured **phase defect 3.01%** (614–619) that already sits in Z₁ = 0.02 + b·0.025.
  Then the far-field certificate's job is to bound the strip→true-exterior error, i.e. (strip operator) vs (𝓛_F
  on the unbounded exterior), which is exactly 638–646.
My reading of the summary is that b is on the coupled model (second case). In that case 650–653 should be read as
bounds on the wake part of the strip-vs-exterior difference near the cut. They are consistent with the 3% phase
defect: k=1 base sensitivity is ~0.5%/(unit ΔU), and the near-cut deficit effect is a phase/speed error that the
strip DOES include.

Action: confirm on couple_abc which closure its outer strip uses at its far end and at its lateral edges. That
decides whether the strip's truncation error is bounded by the 646 continuum far-field constant (expected) or
needs a separate DtN at the strip end.
