# 650 — Interface through the NK architecture: the far field enters Z₁ as a DtN defect of ~5%, not b

## Architecture (from 520/527/569)
The disc block (r ≤ R, R = 48) is closed per harmonic k by the frequency-kΩ **free-Oseen exterior DtN**, plus
a frozen wake-defect correction g (gA, gB). A = gal's discrete inverse composed with this closure. Since g is
frozen, the closure's LINEARIZATION is exactly the free-Oseen DtN. Therefore:
- b = ‖A‖ already contains the free exterior. The far-field resolvent (158–215) is NOT added to b.
- The true exterior's linearization differs by the wake: DF_true − DF_model = δDtN (wake transport + production in
  r > R). It enters **Z₁** as ‖A δDtN‖ ≤ b·‖δDtN‖ (527 Z₁ item (ii), linear part).
This replaces the sharp-cut Schur loop of 648–649, which was the wrong architecture.

## Measurement (ddtn.py, k=1, far box [60,1000] standing in for r > 48, PH+WB, dx=2, dy=0.75)
Inflow boundary data (source on the first column) → exterior vorticity → induced velocity on the circle r = 48
(181 points, all angles), worst data by power iteration:
| exterior model | ‖data → u on circle‖ |
|---|---|
| free Oseen (the closure's linearization) | 0.248 |
| wake defect (full 𝓛 minus free) | **0.0134** |
Relative defect ≈ **5.4%**. The wake's long-wave amplification lives far downstream, and only its Biot–Savart
far field returns to the circle, so the defect is small even though ‖𝓛_F⁻¹‖ ≈ 160.

## Budget reading (indicative)
Z₁ gains ≲ b·0.054·θ, where θ ≤ 1 is the share of the disc response that passes through the exterior closure.
Compare the phase-defect term b·0.025 already in 621's Z₁ = 0.02 + b·0.025. With θ ~ 0.3–0.5: +b·(0.016–0.027).
At b = 15 this moves Z₁ from 0.40 to ~0.64–0.80. **Tight: worst case (θ=1) fails at b=15.** So θ and the
defect must be measured properly in the disc solver's norm, not on this stand-in geometry.

## Next
1. Redo with the true geometry: exterior of the circle r = 48 (not a box from x = 60), so the near-circle wake
   between x = 48 and 60 is included in the defect.
2. Measure θ: the disc solver's sensitivity to ψ/DtN data on r = R, per harmonic.
3. k=2–4 defects (expected smaller: shorter wakes, weaker production).
