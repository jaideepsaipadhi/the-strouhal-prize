# 520 — First direct Y₀: the forced linear response to the orbit residual (R60_4)

## Setup
- **Forcing.** f = −r_ω(x̄), the orbit's strong vorticity residual. It is computed exactly per mode from the gal coefficients (export_force): Ω_t + U·∇Ω − νΔΩ at the quadrature
  points, with 44 time samples, as time harmonics of its θ-modes |m| ≤ 256.
- **Stepper.** The banded C stepper (integ6c) with forcing, m0free outer condition, MM = 256, NTG = 1024. One period from v = 0, which gives g = ∫Φ(T, s)f(s)ds and its trajectory.
- **Only the out-of-band part is applied (FMASK = tail).** The in-band part, which is gal's tested set (|m| ≤ 96 for r < 8 in the zone, |m| ≤ 128 beyond), must not be applied
  through its *elementwise* strong residual. Its weak projection came out at 2.2e-2 of ⟨ω_t, φ⟩, which is not Galerkin-small, because the elementwise strong residual omits the
  inter-element jumps ν[ω_r]. gal satisfies the full weak form, so the true in-band weak residual is gal's discrete residual, about 2e-6, and that part is negligible.
  With the jump-free elementwise residual, the in-band-only response was 8.5e-2 at t = 1.7, which is spurious. With tail-only forcing the weak in-band projection is 5e-6 of ⟨ω_t, φ⟩.

## Result (L² velocity norm over the computational domain)

| domain | ⟨tail forcing, φ⟩ | sup_t ‖v‖_{L²} over one period | ‖v(T)‖ |
|---|---|---|---|
| r ≤ 36 | 8.6e-4 | 6.5e-5 | 4.2e-5 |
| **r ≤ 60** | 4.3e-3 | **5.9e-4** | 5.6e-4 |

At r ≤ 60 the response saturates within about 5 time units. It is a forcing–transport balance, quasi-steady, so the periodic solution v₀ = (I − M)⁻¹g has the same size up to the
non-neutral Floquet factor, ≤ 1/(1 − 0.63) ≈ 2.7. The neutral, phase/Ω, direction is absorbed by the bordering.

## Reading: 514's Y₀ ~ 1e-5 was an underestimate by about 50×
- 514 inferred 1e-5 from *pointwise* indicators: the W–gal ψ difference of about 1e-6, the δ amplitude, and the Ω spread. The NK norm is L^∞_t(H¹) over the domain. The response is spread over
  the wake region 40–60 (area ~ 10³), so the L² norm picks up √area ~ 30, and the out-of-band forcing at r = 40–60 (5× the r ≤ 36 part) dominates.
- **Y₀ ≈ 6e-4 (L², r ≤ 60, one-period proxy); the H¹ norm is larger.** NK condition 2Y₀bL with L = 4:
  - b = 50, the transport floor: 0.24, which only just meets the < 0.25 requirement;
  - b = 300: 1.4, which **fails by about 6×**.
- **The global problem is worse still.** The response leaves r = 60 and keeps growing in the W region, which has its own residual. So an *unweighted* global NK is not closable with
  the current orbit. The weighted norm (512/513) cuts both the response (e^{−ηx}, x ≈ 40–60) and b. 513 showed the trade-off against Z₂ ~ e^{ηX} is unfavourable when the residual sits
  downstream. But that analysis used Y₀ = b·Y, and it should now be redone with this directly measured, *localised* Y₀.

## Next
1. Weight the response directly. Compute sup_t ‖e^{−ηx}v‖ from the stored trajectory for η = 0.02–0.1, which is post-processing only.
2. Redo 513's optimisation with this Y₀(η) and a b(η) estimate.
3. Measure the H¹ part. The m-tail response is high-m, so |∇v| ~ (m/r)|v| ~ 4|v|.

## Weighted norms and location of the response (final state, r ≤ 60)

| η | ‖e^{−ηx⁺}v‖_{L²} | ‖e^{−ηx⁺}ω‖_{L²} (H¹ seminorm) |
|---|---|---|
| 0 | 5.6e-4 | 1.5e-3 |
| 0.02 | 4.1e-4 | 1.1e-3 |
| 0.05 | 3.8e-4 | 1.0e-3 |
| 0.10 | 3.8e-4 | 9.9e-4 |

Location of ‖v‖² and of the tail forcing ‖f‖²:

| sector (θ) | response r 36–60 | forcing |
|---|---|---|
| wake \|θ\| < 20° | 0.45 | 0.22 |
| lateral 20–120° | 0.14 | 0.50 |
| upstream > 120° | 0.41 | 0.28 |

99% of ‖v‖² lies at r > 36.

**Reading.**
- **The response is local and quasi-steady, not transported.** It sits where the forcing sits, at r = 36–60 in *every* sector, including upstream. It is not a wake-transport effect.
- **The streamwise weight saturates at about 0.7× by η ≈ 0.05.** The upstream and lateral parts have x ≤ 0 and are not down-weighted. **513's weighted route gains at most 1.5× on Y₀ here.**
- **The tail forcing is the out-of-band part of gal's products at r = 36–60 all around the circle.** It is the m-tail (|m| > 128) plus the k-tail (|k| > 10). Unweighted in L², it is not wake-confined.
  The V′ weighting of 509, (r/m)² ≈ 0.06, made it look wake-dominated and small, but the NK norm sees the full L²/H¹ response.
- **NK status.** Y₀ ≈ 6e-4 (L²) to 1.5e-3 (H¹), a one-period proxy, against a requirement of ≲ 1/(8bL) ≈ 1e-4 (b = 300) to 6e-4 (b = 50), with L = 4.
  **It fails by 1.5–10×. There is no weighting lever.** The remaining lever is the out-of-band residual itself, i.e. resolution: M > 128 and K > 10 in gal at r ≈ 36–60
  (511 §7(i)), which is blocked by the PC memory. Alternatively, move the gal/W interface inward, so the r ≳ 36 region is carried by W, which resolves the wake but must then resolve the
  upstream and lateral annulus too.
