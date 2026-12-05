# 758 — Why the time shift is not a μ=1 mode: the strip model's base fails its own equation by 2–4 %

1. Shift-vector test (`scripts/a412/ydot.py`, `shiftchk.py`). I built ẏ(0) in the libdisc basis from the orbit ψ harmonics:
   ψ̇_m = Σ_k ikΩ ψ_{k,m}, least-squares through the pivot/fill map. The fit residual is 2e-4 for m ≥ 1 and 2.6 % for
   m = 0. The strip part is Ḃ = Σ 2Re(ikΩ wb_k). Applying E three times, the Y block goes 24 → 2.6 → 2.8 → 7.3 and
   successive differences stay O(1): it is not an eigenvector. Part of this is my m = 0 construction (E replaces the
   pivot by the m=0 edge-solver value A0, and the ẏ m=0 fit is poor). So the test is not decisive alone. It agrees
   with 755.

2. Decisive check: is the strip base a solution of the strip equation? At t = 0 and t = T/4 I evaluated
   R_B = ∂_t w̄ + ∇·(U w̄) − νΔw̄ for the base actually used in the coupled model (stripbase.make: W interpolated in
   similarity variables, mean + K = 6 harmonics, harmonic velocities by Biot–Savart of strip vorticity only), on
   r > 48 away from the boundary rows:

   | x range | t = 0 | t = T/4 |
   |---|---|---|
   | 48–60 | 0.023 | 0.019 |
   | 60–80 | 0.020 | 0.018 |
   | 80–98 | 0.020 | 0.023 |

   ‖R_B‖/‖∂_t w̄‖, 2nd-order stencils. On 48 < x < 60: h = 0.25 → 0.026, h = 0.125 → 0.037. It does not drop
   with h, so this is a genuine residual of the base, not stencil error.

Reading. A linearization about a base that solves its equation only to 2–4 % has no exact time-shift
eigenvector. This explains 755 at least as well as the fixed clock of 756. The phase is fine (757).

Scope (important). This is the strip *model's* base, not W. The certified strip term of Y (1.16e-5, `whm1.py`) is
W's own residual in H⁻¹, measured from `wres.npz`; it is untouched. What is at stake is the operator. E is the
derivative at a base that differs from the certified approximate solution by an O(2–4 %) dynamical residual, so
an NK built on E carries a defect term of size ‖A‖·‖DF(true) − DF(strip-model)‖ in Z₁. With ‖A‖ in the hundreds
(752 transient), that defect is not small.

Suspects, in order:
  (a) harmonic velocities Uk, Vk from Biot–Savart of strip-only vorticity (the disc region and |y| > 12 are
      omitted), while the mean uses W's ψ;
  (b) truncation to K = 6;
  (c) linear interpolation of W in (log x, η).

Next: recompute R_B with the base velocity taken consistently from W's ψ for every harmonic (removes (a)), then with
K = 10 (b), to find which one drives the 2–4 %. The strip base in the operator should be the W fields at the
certified accuracy, or E is the linearization of a different flow.
