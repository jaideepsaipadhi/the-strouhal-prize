# 813 — Dissecting the 2 % Kelvin error: it lives in the overlap annulus inventory

Kelvin datum: Γ(R) = GT0 − Σ_own ω + Σ_ann ω − lost, with own = strip cells r > RC, ann = strip cells RC < r ≤ RO
(binary masks on the strip grid, cplstep.py:37), lost = vorticity leaving the strip.

1. Baseline (kelchk.py along the exact phase mode, period ≥ 1): |u_K − u_T|/|u_T| = 1.8 % (period 0 is the
   zero-record transient, 100 %).
2. Sub-cell (fractional) weight for the r = RO circle (SMASK=1, cplstep.py) makes it *worse*: 5.0 %, 4.6 %. The
   staircase of the RO circle is not the error; with the binary masks it partly cancels against the RC side
   and the disc's GRd(Y₀) in GT0.
3. Regression of the error e(t) = 2πR(u_K − u_T) on the inventory terms (SMASK run): corr with ann 0.91, own 0.72,
   lost −0.42; e ≈ 0.033·ann − 0.093·lost + 0.014·own − 0.015 leaves residual 4.2e-3 vs 2.6e-2 rms.
   So the error is a few-per-cent *mis-weighting* of the inventory terms, dominated by the overlap annulus
   RC < r ≤ RO, where the same vorticity is represented twice (disc spectral field and strip grid) and the
   inventory takes it from the strip grid.

Reading: Γ(R) is a difference of O(0.5) terms (own ≈ 0.75, ann ≈ 0.49, lost ≈ 0.27 rms) giving O(0.57); a few % error
in the overlap-annulus quadrature becomes the 2 % Kelvin error that the amplified m = 0 directions then carry into Z₁.

Fix direction (rigorous, not calibration): take the annulus vorticity from the disc's spectral field
(2π∫_{RC}^{RO} ω₀ r dr, exact quadrature) in both GT0 and the running inventory, so the strip grid only supplies
r > RO and the outflow. The calibrated fit above (6× reduction) shows the size of the prize but is not admissible
in a proof.

## 813b — instantaneous Kelvin (no inventory) is far worse
KINST=1: Γ(R) = Γ_disc(RC) (2π∫₁^{RC} ω₀ r dr from the disc vorticity, cplstep's G) + Σ_ann ω_strip. No time
accumulation, no 'lost'. Along the phase mode: 807 %, 61 %, 49 % (periods 0–2), corr 0.93, mean offset 5.8e-4.
So the strip's annulus vorticity and the disc's vorticity are not mutually consistent at the few-10 % level in the
overlap: the inventory works (2 %) only because it is self-consistent *within* the strip over time. The overlap
annulus is where the two discretisations disagree, and that disagreement is what any Kelvin formula inherits.
Net: three alternatives tried (sub-cell circle weights, local flux closures, instantaneous split) — all worse than
the inventory's 2 %. Getting Γ(R) to 1e-3 requires the disc and strip to agree on the overlap vorticity itself.
