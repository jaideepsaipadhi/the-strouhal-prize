# 512 — Option (iii) checked on paper: b is NOT ≈ 10. Lower bounds for b = ‖DF⁻¹‖ in L^∞_t(H⁻¹) → L^∞_t(H¹)

All three bounds use explicit test forcings, so they are lower bounds on any certificate's b in this norm pair.

## 1. Energy route (what a crude certificate would get)
Advection and ∂_t are skew in L², so energy gives only ν‖∇u‖² ≤ ‖f‖_{H⁻¹}‖u‖_{H¹} + (u·∇Ū term). On the annulus 1 < r < 60 with u = 0 only at
r = 1, Poincaré gives c_P ≈ 2R/π ≈ 38, so ‖u‖_{H¹} ≤ √(1 + c_P²)‖∇u‖. Then b_energy ≈ c_P²/ν ≈ **3.6e4**. That is useless, and it is an upper bound
from a bad method, not the truth.

## 2. Transport lower bound (true b is at least this)
Take steady f of size f₀ supported on a box of streamwise length ℓ and width w in the near wake at x₀. With U ≈ 1, the response is advected
downstream until it leaves at r = R. Downstream of the box u ≈ ℓf₀ over the strip (R − x₀) × w, with viscosity negligible over this
distance at scale w ≳ √(ν(R − x₀)) ≈ 1.5. Then

  ‖u‖_{L²} ≈ ℓf₀ √(w(R − x₀)),  ‖f‖_{H⁻¹} ≤ ‖f‖_{L²} = f₀√(ℓw)

so b ≥ ‖u‖_{H¹}/‖f‖_{H⁻¹} ≥ √(ℓ(R − x₀)). With ℓ ≈ R − x₀ ≈ 50 this gives **b ≥ 50**. Taking f at scale > 1 makes
‖f‖_{H⁻¹} ≈ ‖f‖_{L²} sharp, so nothing is lost in the norm.

## 3. Wake amplification
The near wake is convectively unstable. 472 measured the unweighted transient growth rate γ ≈ 0.18 and an amplification bound of about 33 over the
transit at δ = 0.05. A forcing aligned with the most amplified packet multiplies §2 by up to that factor, so **b ~ 50–1600**, and the realistic
middle is a few hundred.

## 4. Consequence
NK with L ≤ 4: Y ≲ (1 − Z₁)²/(8b²).

| b | Y needed (Z₁ = 0.5) |
|---|---|
| 50 (floor) | 1.2e-5 |
| 300 | 3.5e-7 |
| 1600 | 1.2e-8 |

**R60_4's Y ≤ 2.18e-4 fails by 20× at the absolute floor and by about 600× at the realistic b.** Option (iii) is killed, and the 510 target of 5e-5 was
itself optimistic. It assumed b ≈ 1/ν, which ignores transport.

## 5. Reading
- **The binding issue is not M or the lift.** It is that b is large in an unweighted norm. The approximate orbit would need Y ~ 1e-7–1e-6, three
  orders below anything reachable at R = 60 / M = 128 (511 §7).
- **The real lever is the norm, not the residual.** A streamwise-weighted norm, e^{−ηx}-type as in 470–472, suppresses transport and amplification:
  the response leaving downstream is down-weighted. 472 had kept NK unweighted to avoid the conversion factor 33. In a weighted NK norm:
  - b drops towards the Floquet part alone;
  - Y must be measured in the weighted dual, where the m-tail at r = 40–60 (x ≈ 40–60) is down-weighted by e^{−η·50} ≈ 0.08 at η = 0.05;
  - Z₂ picks up the weight ratio. The bilinear term is local, so this costs about 1.
- **That is the next thing to set up on paper.** A weighted-norm NK, with b, Y and Z₂ all in the same e^{−ηx} norm. The m-tail weighting alone gains
  about 12× on Y, and b loses the transport factor.
