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
