# 667 — Z₁(i), the truncation tail: mechanism and where it bites (scoping, numbers by hand)

Frame: period-map NK on the disc state (nb = 345 radial × NM = 65 azimuthal modes in arn_psi; the stepper itself
runs MM = 64 with NTG = 256). Z₁(i) = ‖(I − Ψ_N)⁻¹(Ψ − Ψ_N)‖ on the ball, Ψ_N the truncated period map.

## Two regimes of the azimuthal tail (m > m_N)
Damping per period of mode m at radius r: exp(−νm²T/r²), with ν = 0.04, T = 16.4.
| r | m_N = 64 | m = 128 | m = 176 |
|---|---|---|---|
| 10 | e^{−27} | e^{−107} | e^{−203} |
| 30 | e^{−3.0} | e^{−12} | e^{−23} |
| 48 | e^{−1.2} (0.31) | e^{−4.7} | e^{−8.8} |
- Inner disc (r ≲ 25): the tail is diffusion-dominated at m_N = 64. Ψ − Ψ_N is exponentially small there.
- Outer annulus (30 < r < 48): at m_N = 64 the tail is advection-dominated: the cell Péclet number U·r/(νm) is
  ≈ 19 at r = 48. A truncated tail direction is not damped within a period there. It is mostly carried out through
  r = 48 (transit ≲ 1 period for the downstream half), but the upstream/lateral half moves inward along the
  stagnation-side streamlines.

## Consequence
Z₁(i) is negligible except possibly from the outer annulus at m ≈ 64–130. Options, cheapest first:
1. Raise m_N in the outer annulus only (radially varying truncation, m_N(r) ∝ r: m_N(48) ≈ 176 gives e^{−8.8}).
   gal already does this (|m| ≤ 96 for r < 8, ≤ 128 beyond, 520). The period-map stepper (MM = 64) should match.
2. Bound the outer-annulus tail by transport: in the energy identity, advection is skew, so the tail's growth is
   bounded by production and strain of the base flow there. Both are small at r ≈ 30–48 off the wake axis
   (|∇U_b| ≲ 0.05), which gives Z₁ tail ≲ b_tail·0.05·(per-period exposure). Then a weighted norm in r
   (downstream weight, as 449/613) makes the outflow count.
3. Measure directly: Ψ − Ψ_N by running the stepper at MM = 64 vs MM = 128 on the stored slow vectors and on a few
   tail-heavy probes. One application each (≈450 s).

## Flag
520 noted that gal's in-band test set is |m| ≤ 96 for r < 8 and ≤ 128 beyond, but the period-map state here is
NM = 65. If b and Z₁ are taken in the MM = 64 model while Y₀ is taken from gal at m ≤ 176, the norms differ. The
proof needs one consistent truncation (the stepper's MM) with Z₁(i) charged against it.
