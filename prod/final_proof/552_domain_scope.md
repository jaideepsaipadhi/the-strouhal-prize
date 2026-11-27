# 552 — Before any 10 h run: the certificate operator must include the far wake to x ≈ 600. The integ6c disc model (r ≤ 48, m0free, ψ(RO) = 0 for m ≥ 1) is not that operator.

## Why it matters now
The direct-column route (551) computes K on the band of a **specific linear operator**. If that operator differs from the true linearization of the
coupled gal + W exterior problem by more than the Z₁ budget, the run certifies nothing. Two discrepancies:

1. **Outer condition of the disc model.** m0free with ψ(RO) = 0 for m ≥ 1 is a rigid-lid image condition. 519 measured its effect on near-field
   (r < 7) one-period responses: 6% at RO = 14 and 0.3% at RO = 36. It decays like (r/s)^m times the exited vorticity. **For near-body columns at
   RO = 48 it can be bounded analytically** (Lemma T below). **For wake-strip columns near r = 48 it is O(1)**: their own induced field at RO is not small.
2. **The wake strip does not stop at r = 48.** Lemma (b) of 540 (an analytic far-wake bound) was killed, so the wake must be in the computed band
   for as long as the vortex street drives the source term u·∇Ω.

## How far the street goes (W48 dump: W's first time harmonic a₁(x), max over the strip)
| x | 40 | 60 | 100 | 200 | 400 | 800 | 1500 |
|---|---|---|---|---|---|---|---|
| max\|a₁\| | 6.4e-2 | 4.5e-2 | 2.8e-2 | 8.9e-3 | 9.4e-4 | 2.1e-5 | 1.3e-6 |

The oscillating street decays exponentially beyond x ≈ 150, at about 0.012 per unit length, and is gone (≤ 1e-3 of its near value) by
**x ≈ 400–600**. Beyond that the wake is the steady mean deficit (Oseen-like). The wake Reynolds number deficit × width/ν is constant along an Oseen
wake (momentum conservation), O(10) here. Whether that is below the local instability threshold is the content of a **far-wake lemma (F)** still to
be proved: with the oscillation gone, the source is the steady mean shear, and the question is linear (in)stability of a slowly spreading parallel wake.

## Revised band
- **Wake strip 48 < x ≲ 600:** width ≈ 8 → 20 (√x growth); area ≈ 8e3; κ_W ≈ 1.5–2 (vorticity criterion, 540) → **≈ 2.5e3 extra columns.**
  Columns there are cheap in resolution but need W's parabolic coordinates.
- **Total band ≈ 4e3.** Direct-column cost ≈ 4e3 × (half period) ≈ **2.5× the 551 estimate.**

## What must be built first
1. **The linearized coupled operator:** a W-region linear stepper (parabolic coordinates, the same IMEX/SDC structure), coupled to integ6c through
   the same interface data as the nonlinear gal/W coupling (the closure g and the source/trace exchange). This is the certificate operator.
   Without it, any column computation is of the wrong operator.
2. **Lemma T (passive-region truncation):** for data and sources inside r ≤ 10, the rigid-lid error at RO is ≤ Σ_m (10/RO)^m·(vorticity flux
   through RO). That is ≤ (10/48)·(exited L¹ vorticity) for m = 1. Proved from the harmonic expansion plus 540 Lemma (a). **Valid for near-body
   columns only.**
3. **Lemma F (far steady wake):** linear stability with explicit decay for the parallel spreading Oseen wake at the measured deficit/width,
   beyond x ≈ 600.

## Order of work
Lemma T (paper) → Lemma F (paper plus a cheap 1D Orr–Sommerfeld-type check of the local wake profiles) → the W linear stepper (code) → the
direct-column run (≈ 25 h; it can be chained in foreground calls if needed).
