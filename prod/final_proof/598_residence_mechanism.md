# 598 — Why σ_min(I−Ψ) keeps falling: residence-nilpotent advection. Lemma: b ≤ Σ_{k<N} ‖Ψ^k‖ + tail, where N is the number of periods a disturbance stays inside the disc.

## Mechanism
Units: cylinder radius 1, T = NST·H = 16.4 (St = 2/T = 0.122), disc R = 48.

A perturbation in the near wake is carried downstream at the vortex convection speed U_c ≈ 0.85. Over one period it moves about U_c T ≈ 14 radii, and leaves the disc after

  N ≈ (48 − 3)/14 ≈ 3–4 periods.

During its residence, Ψ acts on such a disturbance like one step of a downstream shift by one wavelength, times a convective gain g per period. Past r = R the disturbance belongs to the exterior, which the Schur complement has already absorbed. Discretise the disc wake into N slots of one wavelength each. Then

  Ψ ≈ g·J_N (J_N the nilpotent lower shift), so (I − Ψ)⁻¹ ≈ Σ_{k<N} g^k J^k.

This is the shape seen in 597:
- the near-1 Ritz values wander, because a nilpotent shift has no eigenvectors to converge to;
- σ_min keeps falling as Krylov resolves longer wave trains;
- the weakest vector sits at 10<r<44 with broadband m.

## Lemma (rigorous form to prove)
Suppose ‖Ψ^N‖ ≤ ε < 1. Here N is the residence count, and ε is fixed by viscous decay plus leakage into the exterior over N periods. Then

  ‖(I−Ψ)⁻¹‖ ≤ (Σ_{k<N} ‖Ψ^k‖)/(1 − ε).

Proof: (I−Ψ)⁻¹ = (Σ_{k<N} Ψ^k)(I − Ψ^N)⁻¹, and the second factor is a Neumann series. ∎

The hypothesis does not need a spectral gap. It needs a transient-growth bound over finitely many periods, which is exactly what non-normal wake flows do supply. The phase direction is handled separately: restrict to the phase complement, where Ψ^N must still contract, since the phase mode is the only neutral piece at μ = 1 once the net-circulation constraint holds (592).

## Size
Toy model 1/σ_min(I − gJ_N):

| N | g=1.0 | g=1.3 | g=1.6 | g=2.0 |
|---|---|---|---|---|
| 3 | 2.25 | 2.92 | 3.76 | 5.16 |
| 4 | 2.88 | 4.28 | 6.37 | 10.55 |

The observed 3.54 at k=16, still rising, fits N≈4 with g≈1.2–1.6. That predicts **b of roughly 5–10** in the velocity norm, not hundreds and not infinite. This is a prediction, not yet a bound.

## Consequences
1. b is set by transient convective gain over about 4 periods, not by an eigenvalue. The certificate should bound ‖Ψ^k‖ for k ≤ N (finite-time energy or resolvent estimates on the wake), not compute σ_min by Krylov.
2. Shrinking the disc lowers N. For example, R = 24 gives N ≈ 1.5 and b ≈ 2–3 by the same estimate. The wake residence is then moved into the exterior operator D, which is handled analytically by the conveyor Lemma 2 (588). This is the real lever.
3. Plain Arnoldi was hopeless here: on a nilpotent-like operator, Krylov needs about one vector per resolved wavelength × m-band.

## Next
Estimate ‖Ψ^k‖ for k = 1..4 directly. Each Ψ^k x costs k Ψ-applications, and a few random plus Krylov-σ_min start vectors are enough for power estimates. Then check ε = ‖Ψ^4‖ < 1.
