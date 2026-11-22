# 492 — CORRECTED (see the end): the septic lift is not closer to gal's lift; the old interpolator stays the default

# 492 — the fine-table lift sampler was not one function; fixed (septic Hermite, C³)

## Finding
`liftlib.Lift.fields` (the 442 wake lift, used by w_s1.sample, orbit_sups, couple, integ1) interpolated each derivative channel separately:
- ψ: quintic from (ψ, ψ′, ψ″)
- ψ′: cubic from (ψ′, ψ″)
- ψ″: cubic from (ψ″, ψ‴)
- ψ‴: linear

The four channels are therefore not derivatives of one function. Measured on 2.3 ≤ r ≤ 15 as max_r Σ_m |difference| (a bound on the pointwise difference at any θ), against the consistent version below:

| channel | ψ | ψ_r | ψ_rr | ψ_rrr |
|---|---|---|---|---|
| error | 1e-9 | 5e-7 | 2.0e-5 | **1.6e-3** (field size 4.8e-2, about 3%) |

The ψ‴ error peaks at r ≈ 13.7.

- ψ‴ enters ∂_rΩ, so the vorticity-gradient coefficient of the linearised operator, and the DTGU envelope, were off by up to 1.6e-3.
- ψ″ enters strain and Ω.
- gal's own Newton is **not** affected. It uses `GAL_WAKELIFT`, the lift sampled with exact derivatives at gal's quadrature radii (liftbuild.py), not this interpolator. So the orbit solve is consistent; only the downstream sampler was wrong.

## Fix
The table stores exact (ψ, ψ′, ψ″, ψ‴) at the knots r_f (spacing 0.1). On each cell, the septic Hermite with those 8 data is a single degree-7 polynomial. All four channels are now its exact derivatives (`fields7`). Checks:
- It reproduces the knot data to 6e-14.
- The derivative consistency is at the finite-difference level (1e-10 to 1e-12).
- It is C³ across knots, so ν Δω has bounded jumps and no delta layers.
- It differs from the underlying lift by O(h⁸ ψ⁽⁸⁾), which is negligible. The certificate's ū is now *defined* with this lift, and the orbit residual Y must be computed for exactly this function.

Septic is now the default. `LIFT_SEPTIC=0` restores the old interpolator for reproducing old numbers.

## What must be redone
The strain/W/DTU/DTGU envelopes (465/485) were computed from the old channels. The cells of orbit_sups already split at the lift knots, and the septic lift is polynomial per cell with derivative degrees 4–7 ≤ p+1. So the Ehlich–Zeller cell structure carries over unchanged; only the envelope values need recomputing. Then cert_near (N̄ = 209, next eigenvalue 0.1065 against threshold 0.105) is rerun on the new strain envelope.

Status: the strain envelope rerun (orbit_sups.py 15, default NTH 4096, NT 256) did not finish within 30 min and was stopped. The rerun of all four envelopes is a batch job. The cheaper route is to bound the change instead of recomputing: new envelope ≤ old envelope + (channel-error bound above, times the per-quantity coefficient). For strain that is about 2e-5 absolute, against a 1.4% eigenvalue margin in cert_near, so it is safe by inspection. For DTGU it is 1.6e-3, which must be checked against wherever DTGU is used.

## The envelopes do not need rerunning (liftdiff_bound.py)
None of the four envelopes uses the bad channel ψ‴:
- W and DTU use ∇ψ (channels ≤ 1);
- strain and DTGU use Hess ψ (channels ≤ 2).

Bound on the change, per cell:
- On each lift cell, old and septic channels 0–2 are both polynomials of degree ≤ 7 in t.
- Their difference is bounded by its Bernstein coefficients, then summed over m with |m|^j / r^j weights (1/r ≤ 1/r_cell). This is rigorous up to float rounding of about 1e-15.

Result on 2 ≤ r ≤ 18.5:

| bound | value |
|---|---|
| Σ_m sup\|Δψ\| | 1.6e-8 |
| Σ_m sup\|Δψ_r\| | 2.2e-6 |
| Σ_m sup\|Δψ_rr\| | 1.2e-4 |
| \|Δ∇ψ\| | ≤ 2.2e-6 |
| \|ΔHess ψ\| per entry | ≤ 1.2e-4, so ≤ 2.4e-4 in Frobenius norm |

∂_t costs a factor ≤ KΩ = 1.15.

Consequences for the envelopes (485):
- \|U − U_∞\|: +2e-6.
- \|∂_tU\|: +3e-6.
- \|∇∂_tU\|: +2.7e-4 on 0.116 (0.24%). So G₁ goes from 0.233 to 0.2333 and the absorption condition κθ ≥ 27.1. Harmless.
- Strain: +2.4e-4 (Frobenius norm, absolute).
  - In cert_near the strain enters the quadratic form as a multiplication term, so the eigenvalues move by at most sup|ΔS| ≤ 2.4e-4.
  - The margin is 0.1065 − 0.105 = 1.5e-3, about 6× the shift.
  - So N̄ = 209 stands. Inflate the envelope by 2.4e-4, rather than recomputing it.

The only object that really changed is ∂_rΩ (channel 3). It enters the linearised operator (integ1 coupling, now fixed by default) and the orbit residual Y (not yet built; it must use fields7).


## Correction (same day)
Compared with gal's own lift samples P at gal's quadrature radii (the lift the orbit was actually solved with), the septic interpolant is **worse** than the old per-channel interpolator. Error Σ_m|·|, max over k:

| r | septic ch2 | septic ch3 | old ch2 | old ch3 |
|---|---|---|---|---|
| 2–8 | 9e-7 | 6e-5 | 3e-8 | 2e-5 |
| 12–15 | 5e-6 | 8e-4 | 6e-8 | 2e-5 |
| 15–20 | 5e-5 | 1.5e-3 | 1e-7 | 1e-4 |

- The knot data in the fine table are not mutually consistent to high order. Forcing one degree-7 polynomial through all four derivative values per cell amplifies that inconsistency. The "1.6e-3 channel error" above was mostly the septic's own error, not the old interpolator's.
- So: old default restored (`LIFT_SEPTIC=1` keeps the septic for reference). The envelope conclusions still hold, since old ≈ gal to about 1e-7 in channels ≤ 2.
- The integrator's ∂_rΩ was fine all along, to about 2e-5 to 1e-4.
- What remains true: neither table interpolant is exactly one function. For Y, and for the certificate's ū, the lift should be evaluated from liftbuild's exact Biot–Savart formulas, not from the table.
