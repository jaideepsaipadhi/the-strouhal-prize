# 644 — The transport–diffusion transfer gap is O(h_x²) ≈ 5.5 h_x², not O(h/ν): corrects 639 §2

Phase-factored envelope, constant (frozen) coefficients: σ = ikΩ + U'i(ξ+κ) + ν((ξ+κ)²+η²), κ = −kΩ/U, and the
exact symbol σ_h of the stencils used in tneum (central D1, D2, D2p = D2 + 2iκD1 − κ²). Exact sup over the
grid's Brillouin zone of |1/σ − 1/σ_h| (symb.py, symb2.py):

| h_x | U'=1.00 | 0.95 | 0.90 | 0.83 (wake-centre min) | max |1/σ| at U'=1 |
|---|---|---|---|---|---|
| 4 | 63.0 | | | | 170.3 |
| 2 | 21.8 | 21.5 | 21.2 | 20.8 | 170.3 |
| 1 | 6.0 | 6.0 | 6.0 | 5.9 | 170.3 |
| 0.5 | 1.5 | 1.5 | 1.5 | 1.5 | 170.3 |

h_y (0.25–0.75) does not matter; k=2 gives 15.8 / 5.4 at h_x = 2 / 1. Clean h_x² scaling, uniform over the
coefficient range present in the wake.

**Correction to 639 §2.** 639 multiplied the relative symbol error at the grid scale (O(h/ν)) by the resolvent
maximum 158. But the maximum of |1/σ| sits at ξ ≈ 0 (the free-Oseen long wave), where the relative error is
O(ξ²h²) → 0, while at the grid scale both |1/σ| and |1/σ_h| are already small. The difference must be taken
frequency by frequency, not via a Neumann series. 639's "hopeless" verdict on a-priori transfer is withdrawn
for the transport–diffusion part. (The production-split work in 641–643 stays useful: it isolates the only
part that needs this lemma.)

## Consequence for k=1
Continuum ‖𝓛₁⁻¹‖ ≤ ‖𝓛_h⁻¹‖ + ‖A_tr⁻¹ − A_tr,h⁻¹‖ + ‖T_p𝓛⁻¹ − (T_p𝓛⁻¹)_h‖
                 ≈ 158 + 6 (h_x=1) + ~2  ≈ 166, or ≈ 182 at h_x = 2.
That is the 1.0× level again. Budget back to b ≈ 10–12 from the far field, margin 2–4×.

## What makes it rigorous (variable coefficients)
Frozen-coefficient symbol bounds are the mechanism, not yet the proof. Plan:
1. Split frequencies with a smooth cutoff at |ξ| ~ ξ₀ (ξ₀ ≈ 0.3/h_x).
2. Low part: A⁻¹ − A_h⁻¹ = A⁻¹(A_h − A)A_h⁻¹ on band-limited data. The truncation error is ≤ C h²|ξ|³ there, and
   the outer resolvent bounds come from Lemma R / transit domination (≤181) and the discrete certificate.
   The coefficients vary on scale √(νx) ≥ 2 ≫ h, so the commutators with the cutoff are O(h·|∇u_W|) ≤ 1e-3.
3. High part: both resolvents are ≤ C/(U'|ξ|) by an energy estimate with multiplier ∂ₓ (transport dominant,
   U' ≥ 0.83 > 0), plus ν|η|² coercivity in y. That is a two-line Gårding argument.
Expected rigorous constant: within ~2× of the frozen value ⇒ ≤ 12 at h_x = 1. Next: certify 𝓛_h at h_x = 1
(estimate 157.4 from 638's Richardson) and write out steps 2–3 with constants.
