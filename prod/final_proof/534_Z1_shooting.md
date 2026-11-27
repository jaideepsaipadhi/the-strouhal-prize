# 534 — Z₁ for the shooting form: the tail cut must be at local wavenumber κ_c ≈ 3.5–4, not in angular index. P_N ≈ 3e4 dofs.

## Setting
A = (I − M_N)⁻¹, bordered, with M_N = P_N M P_N. Then
  I − A(I − M) = A(M − M_N) = A(P_T M + P_N M P_T).
On the tail, A ≈ I because M is small there, so

  **Z₁ ≲ ‖P_T M‖ + ‖A_N‖·‖P_N M P_T‖ + (integrator defect terms)**, with ‖A_N‖ ≲ 17 (523/524).

## Measured scattering into, and persistence of, angular tails (RO = 60 model, MM = 96; outputs Mv from the 531 runs)
| | input ‖P_T v‖/‖v‖ for m > 32 / 64 | output ‖P_T Mv‖/‖Mv‖ for m > 32 / 64 |
|---|---|---|
| V₀ (smooth) | 3.8e-4 / 1.7e-7 | 3.0e-2 / **3.1e-3** |
| V₅ (wake Krylov) | 1.5e-1 / 3.0e-2 | 1.1e-1 / **2.4e-2** |

- **Band → tail.** Advection scatters a smooth input into m > 64 at the 3e-3 level per period. That is small: contribution ≈ 3e-3.
- **Tail persistence.** V₅'s m > 64 content drops only from 3.0e-2 to 1.5e-2 (absolute) over one full period. **The angular index is not a spatial frequency at
  large r.** m = 64 at r ≈ 48 is κ ≈ 1.3, and ν′κ²T ≈ 1. The e^{−10} tail decay claimed in 530 used κ_c from the near-body region; it does not hold
  for a global angular cut. **That claim is withdrawn.**

## Required cut
- Tail decay per period: ≤ e^{−(ν′κ² − S_eff)T} (530, energy method).
- For ‖A_N‖·‖P_N M P_T‖ ≲ 0.3, a decay ≲ 0.02 is needed, i.e. ν′κ²T ≥ 4 → **κ_c ≥ √(4/(ν′T)) = √(4/(0.02·16.4)) ≈ 3.5**.
  This is uniform in space. The strain adds only S_eff/ν′ ≈ 2 to κ² at r = 47 (0.045/0.02), and more near the body, where 530's κ_c is larger anyway.
- In angular terms: m_c(r) ≈ 3.5r–4r, i.e. 70–80 at r = 20 and **170–190 at r = 48**. This matches gal's M = 176 band: the orbit resolution and the
  certificate cut coincide.
- **dim P_N ≈ 2·(area)·κ_c²/π² ≈ 2·7.2e3·14/9.9 ≈ 2e4**, plus the near-body strain refinement of about 1.2e4 (530). Total **≈ 3e4 dofs**.
  That is about 20× smaller than gal's 5.7e5. The radial and temporal dofs of gal are not needed: time is integrated.

## Z₁ estimate at that cut
‖P_T M‖ ≲ 0.02 and ‖P_N M P_T‖ ≲ 0.02, with the band → tail scattering at κ_c ≈ 3.5 of order 1e-3 (extrapolated from the table). This gives
**Z₁ ≈ 0.02 + 17·0.02 ≈ 0.35**, so (1 − Z₁)² ≈ 0.42 > 2Y₀bZ₂ ≈ 0.03–0.06 (533). **The shooting NK closes with about 7–14× margin** on these
estimates.

The ‖A_N‖ = 17 factor is the amplitude mode. The tail coupling barely projects onto it (527: 5e-10 overlap for tail-type fields), so the true
‖A_N P_N M P_T‖ is probably about 4.5·0.02 ≈ 0.1. That would make Z₁ ≈ 0.12.

## Constants, shooting form (all L²)
| | value | status |
|---|---|---|
| Y₀ | 4e-5 | measured proxy |
| b | ≤ 17 | Krylov + Stuart–Landau |
| Z₂ | 22–47 | bound (532) with sampled Γ, Φ* |
| Z₁ | 0.12–0.35 | estimate (this doc) |
| 2Y₀bZ₂ vs (1 − Z₁)² | 0.03–0.06 vs 0.42–0.77 | **closes** |

## What turns this into a proof
1. A validated integrator on an adaptive P_N (≈ 3e4 dofs), with interval arithmetic and an off-node defect in V′. This gives M_N, Y₀ and Φ(t, s) bounds.
2. Rigorous tail bounds: the energy method with the S_eff field. These are analytic, given ∇U bounds from the validated orbit.
3. Top-eigenvalue bounds for b, Γ, Γ* and Φ* on P_N.

Every NK ingredient now has an identified mechanism and an estimate inside the closable regime.
