# 186 — Residual bracket (lower + UPPER bound), closure check, budget on ‖PF‖; I2 grid convergence and the box obstruction

## 1. strongres3.py v2: two-sided bound, factor fixed
- Normalisation fixed: the extra ×2π (τ-average) of 185 is removed (185's values ÷ √2π).
- **Upper bound (new):** ‖PF‖² ≤ min_q ‖F − ∇(q e^{imθ})‖² over q ∈ P1 hats on [1, RMAX] (no BC), per (k,m): any q gives an upper bound
  (P = projection onto the orthogonal complement of gradients), and the LS minimum over hats converges from ABOVE. Lower bound = 185's
  weak sup over Dirichlet hats (converges from below). Both are finite computations on the exact F(x̄) — certifiable with interval LS
  (the upper bound needs only a residual evaluation for a chosen q, no inverse): **route to a certified upper bound identified.**
- pol_k16 (16,10,48,16), NS = 500: **‖PF‖ ∈ [0.117, 0.142]** (in-space [0.045, 0.092], tails [0.108, 0.108]).

## 2. Closure check (RMAX = 50, NS = 400)
Restricting to r ≤ 50: in-space [0.029, 0.077], angular tail [0.0365, 0.0365] (vs 0.108 on r ≤ 100). So ~90 % of the angular-tail
energy sits in r ∈ [50, 100]. This is consistent with genuine far-wake under-resolution (wake half-angle √(ν/r) shrinks outward) but
does not exclude a closure-layer contribution near r = 100; a shell [50, 90] vs [90, 100] split is the next check (cheap).

## 3. Budget on the new measure
Thm 116-1 in data-space form: (1−ζ)² > 2L‖A‖²σ²Y₀ with Y₀ = ‖F(x̄)‖_{Y} and Y = L² mod gradients (k ≠ 0; r^a weight at k = 0).
161's core-band formula Y_core ≈ 0.011/(L·C_core²·σ²) keeps its value but now applies to ‖PF‖ (which dominates 140's test-space Y):
**Y₀^max ≈ 1.3e-13 … 1.8e-10** (σ = 24, C_core 1.72e4 … 470). pol_k16's bracket [0.117, 0.142] is 9–12 orders above. The pod
M = 160 / 270 runs (queued, strongres3 v2 attached) measure how much of that the spatial refinement removes.
The r^a weight at k = 0 is not yet included in strongres3 (k = 0 contributes to the in-space part); OPEN.

## 4. I2: grid convergence of the k = 0 exterior block, and why the FD box cannot decide I2
x(k = 0), stream partition, data truncated at XRMAX:
| data | grid | XRMAX 45 | 75 | 100 |
|---|---|---|---|---|
| H⁻¹ (SPH) | N96 / N192 / N384 | 9.99 / 4.16 / **3.62** | 11.64 / 7.52 / **5.93** | 11.83 / 8.49 / **7.04** |
| L² (SP) | N384 | 15.5 | 31.1 | 35.3 |
- Grid: converging from N192 to N384 (−13 % … −21 %), not converged at N96 (185's "saturation" was the N96 artefact, as the referee said).
- XRMAX dependence at N384: H⁻¹ data 3.6 → 5.9 → 7.0 (≈ +4 per unit log r); L² data ×2.3. **Still growing in both classes.**
- **Structural obstruction:** the FD exterior is a Dirichlet box at R_D = 100. At k = 0 a closed box has no radiation/outflow, so a steady
  response to forcing anywhere is global; growth with XRMAX in a box does not measure the whole-plane operator X̂₀. The box test
  therefore CANNOT settle I2 at k = 0 (it could at k ≠ 0, where the XRMAX saturation of 182/185 holds).
- What can settle I2: (i) an open-boundary k = 0 solver (Oseen-DtN or the exact annulus-W DtN of the ppl-010-dtn work at r = R_D,
  with a mean flow continued by the Oseen-wake asymptotics beyond 100), or (ii) the analytic group-A far-wake inverse (similarity/OU
  norm, proved constants at R₀ ≥ 132–200), which forces the 154 hybrid k = 0 norm (I1 DECISION). Neither done here.

## Status
| item | status |
|---|---|
| residual measure | two-sided bracket [lower, upper], both finite, upper certifiable (interval LS) — **BUILT (IND)** |
| closure inflation | ~90 % of angular tail at r ∈ [50,100]; shell split OPEN |
| budget | Y₀^max ≈ 1e-13 … 2e-10 on ‖PF‖ (IND); pol_k16 9–12 orders above; pod M = 160/270 decisive |
| I2 | FD box structurally incapable at k = 0; H⁻¹ numbers grid-converging but domain-growing; needs open-boundary k = 0 solver or group-A route |

## Referee 186 (amendments, supersede the text above where they conflict)
- §1 AMEND: the upper bound is distance from ∇H¹ on [1, RMAX] only. For the whole exterior, q must be extended beyond RMAX and ‖F − ∇q̃‖
  on r > RMAX added (Gap B, OPEN). At m = 0 the lower bound (∇^⊥H¹₀) and the upper bound (mod all gradients) differ by the harmonic
  field e_θ/r (Gap A): lower ≤ ‖P_{∇^⊥H¹₀}F‖ ≤ ‖PF‖ ≤ upper still holds, but they do not converge to the same number at m = 0 — report
  the harmonic component (one inner product per k), OPEN. "Certifiable" → **certifiable in principle; not certified** (Gauss-4 not exact
  on F·r², Gap B, Gap A). Status → "two-sided on [1, RMAX], m = 0 gap open". The v33 rule (certified value = lower bound only) stands.
- §2 AMEND: the projection is nonlocal; the RMAX = 50 problem is a different problem, energies do not subtract. The "~90 % of the angular
  tail at r ∈ [50,100]" claim is WITHDRAWN; only "the [1,50]-restricted residual is smaller" stands.
- §3 ACCEPT (r^a flag kept).
- §4 AMEND: a Dirichlet box at k = 0 is well-posed; the point is that the box operator depends on R_D while the whole-plane k = 0 operator
  has Stokes-paradox log behaviour. The measured +≈4 per unit log r (H⁻¹ data, N384) is consistent with a GENUINE log divergence, so the
  table is possible evidence AGAINST boundedness of X̂₀ in the L²-mod-gradients output with H⁻¹ data — not merely inconclusive.
  "Could settle at k ≠ 0" rests on 182/185 saturation, not proof.
