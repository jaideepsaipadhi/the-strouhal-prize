# 643 — Diagnosing the factor-2 loss; resolvent identity brings k=1 to ≈250

## Where the loss sits (atr.py, PH+WB, dx=2, dy=0.75)
‖A_free,h⁻¹‖ = 173.9, ‖A_tr,h⁻¹‖ = 156.3, ‖𝓛_h⁻¹‖ = 158. Production changes the norm by ~1%; the wake
transport is mildly stabilizing (156 < 174). The 1.69 of 641 is pure triangle loss: (I+T_p)⁻¹ is large on
directions where A_tr⁻¹ is small.

## Resolvent identity instead of a product
𝓛⁻¹ = A_tr⁻¹ − T_p𝓛⁻¹,  T_p𝓛⁻¹ = (I+T_p)⁻¹ A_tr⁻¹ C_p A_tr⁻¹.
The inner A_tr⁻¹ is followed by C_p = (∇^⊥Ω_W·∇)(−Δ)⁻¹ (order −1), so the grid error of the inner solve is
seen only in a negative norm: symbol error ~ |ξ|h²/ν times |ξ|⁻¹ → O(h²/ν), transferable. Measured (tpl.py):

| dx | dy | ‖T_p𝓛⁻¹‖ |
|---|---|---|
| 4.0 | 0.75 | 70.9 |
| 2.0 | 0.5 | 68.7 |

Grid-stable to 3%. Continuum: ‖𝓛₁⁻¹‖ ≤ ‖A_tr⁻¹‖ + ‖T_p𝓛⁻¹‖ ≤ 181 + ~71 ≈ 252 (was 310).
Budget: 252/16.4 ≈ 15.4 per period → b ≈ 16–21 against the ceiling ~25: margin ≈ 1.2–1.5×.

## Remaining loss and how to remove it
Two looseness sources:
(a) 181 (transit domination against FREE Oseen) vs 156 (actual transport operator): the lemma throws away
    the wake's stabilization. A version of the domination with the free resolvent replaced by a
    certified discrete A_tr,h would need the discrete↔continuum walk coupling (642 route 1).
(b) Triangle inequality between A_tr⁻¹ (156) and T_p𝓛⁻¹ (69) whose sum is 225 while the truth is 158.
    Fix: difference form 𝓛⁻¹ − 𝓛_h⁻¹ = (A_tr⁻¹ − A_tr,h⁻¹) − (T_p𝓛⁻¹ − T_{p,h}𝓛_h⁻¹). The second bracket is
    transferable (~2); the first is again the pure transport–diffusion transfer. Everything now reduces to ONE
    lemma: ‖A_tr⁻¹ − A_tr,h⁻¹‖ small for the phase-factored transport–diffusion operator. If ≤ 10, k=1 → ≤ 170.
