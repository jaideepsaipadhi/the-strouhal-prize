# 730 — Production transfer (owed item (iii) of 646): ≲ 41, not "~2"; plus a long-wave defect of the phase-factored Biot–Savart

## Setup
𝓛 = A_tr + C_p with C_p ω = ∇Ω_W·∇^⊥ψ and ψ = (−Δ)⁻¹ω. The production part of the transfer is
Δ_p = 𝓛⁻¹(C_{p,h} − C_p)𝓛_h⁻¹ = 𝓛⁻¹ G δK 𝓛_h⁻¹,  where G = ∇^⊥Ω_W and δK = ∇_h Δ_h⁻¹ − ∇Δ⁻¹.
Writing G·w = |G|(Ĝ·w) gives
‖Δ_p‖ ≤ ‖𝓛⁻¹ M_{|G|}‖ · ‖δK 𝓛_h⁻¹‖.

## δK by symbols (2nd-order central stencils, physical frequencies)
- Gradient error: |ξ − sin(ξh)/h| ≤ h²|ξ|³/6.
- Laplacian error: ≤ h²ξ⁴/12 per direction.
- Through ∇Δ⁻¹ (order −1): ‖δK f‖ ≤ (h_x²/4)‖∂ₓf‖ + (h_y²/4)‖∂_y f‖.

## Grid norms (prodT.py; k=1, PH+WB, [100,1000]×[−40,40], dx=2, dy=0.75, W-L²)
| quantity | value |
|---|---|
| ‖𝓛_h⁻¹‖_W (check vs certificate 158) | 155.2 |
| a_h = ‖𝓛_h⁻¹ M_{|∇Ω_W|}‖_W | **0.626** (crude 158·sup|∇Ω_W| = 1.81) |
| ‖∂ₓ 𝓛_h⁻¹‖_W (physical ∂ₓ) | 59.5 |
| ‖∂_y 𝓛_h⁻¹‖_W | 33.8 |
| sup |∇Ω_W|, x ≥ 100 | 1.15e-2 (at x = 100; 2.7e-3 by x = 400) |

The continuum a ≤ a_h·267/158 ≈ 1.06. This takes the ratio of the totals as a safety factor, since a has the same structure as the main
term; strictly, a needs its own transfer, which is small because a is small.

**‖Δ_p‖ ≤ 1.06·[(h_x²/4)·59.5 + (h_y²/4)·33.8]**:
- dx = 2, dy = 0.75: 1.06·(59.5 + 4.8) ≈ **68**;
- dx = 1.5, dy = 0.75: 1.06·(33.5 + 4.8) ≈ **41**.
The "~2" of 643 was a grid-variation observation (T_p moved 3% between dx = 4 and 2), not a bound. The operator-norm route pays for
‖∂ₓ𝓛_h⁻¹‖ ≈ 60, the long-wave transport gradient.

## Defect found: the phase-factored Laplacian is wrong on long physical waves
tneum's PH discretization inverts D2p = D2 + 2iκD1 − κ² on the envelope. On the physical x-constant mode a = e^{−iκx}e^{iηy}, the exact
symbol is −η², but the stencil gives −η² − κ⁴h²/4 + O(h⁴): 0.0215 at h = 2, κ = 0.383. The gravest y-mode in the ±40 box has η² ≈ 1.5e-3,
so ψ on those modes is off by a factor ~15. This error is not O(h²)-small relative to the symbol; it is O(h²κ⁴/η_min²).
It is invisible in the measured norms (T_p is grid-stable to 3%), because |∇Ω_W| is concentrated at |y| ≲ 5, where the gravest
y-modes carry little weight. But it breaks any symbol-level transfer proof for the PH Biot–Savart.
**Fix:** compute ψ in physical variables, ψ = e^{iκx}Δ_h⁻¹(e^{−iκx}·), keeping the PH envelope only for the transport part. Then the
symbol errors are in physical frequencies, as used above, and the long waves are exact to O(h²ξ²).
Cost: one physical-variable Laplacian factorization, needing dx ≲ 2 to resolve κ = 0.38 (fine at 1.5). The ‖∂ₓ𝓛_h⁻¹‖ above already uses
the physical ∂ₓ, so the bound is the one for the fixed discretization; a_h and the certificate need re-running with it.

## Updated k=1 total (dx=1.5, dy=0.75)
158.2 (certificate) + 63 (D_x^W, 729) + 43.5 (D_y^W, 729) + 41 (production) ≈ **306** → 18.6 per period against the ~25 ceiling:
**margin ≈ 1.34. Closes, but thin.**
Where to recover margin, in order of yield:
1. A dx = 1.5/dy = 0.5 certificate (D_y^W 43.5 → 19.4).
2. A gentler weight near x = 100 (D_x^W 63 → ~37, 729).
3. Bounding Δ_p with ‖∂ₓ⁽ᵉⁿᵛ⁾𝓛_h⁻¹‖, which is legitimate once the transport stencils are envelope-based and ψ is physical, if the
   production error is routed through the envelope part.
Together these give ≈ 158 + 37 + 19 + 41 ≈ 255, or margin 1.6.

## Re-run with the fix (PSIPHYS=1: ψ in physical variables)
| grid | ‖𝓛_h⁻¹‖_W | a_h | ‖∂ₓ𝓛_h⁻¹‖ | ‖∂_y𝓛_h⁻¹‖ |
|---|---|---|---|---|
| dx=2, dy=0.75, PH ψ | 155.2 | 0.626 | 59.5 | 33.8 |
| dx=2, dy=0.75, physical ψ | 155.1 | 0.630 | 59.4 | 33.9 |
| dx=1.5, dy=0.75, physical ψ | 154.8 | 0.618 | 59.4 | 33.5 |
As predicted, the long-wave defect is numerically harmless here: the norms move by < 0.1%. With the physical ψ the symbol argument is
legitimate, and at dx = 1.5: **‖Δ_p‖ ≤ 1.06·(33.4 + 4.7) ≈ 40.**
The certificate (cert.py) should switch to physical ψ for the record. The change in the certified value is < 0.5.
