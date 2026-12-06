# 790 — The orbit residual has no anomalous phase content: its coefficient along the phase mode is O(‖r‖), not O(‖r‖/γ)

Computation (`scripts/a412/resw.py`, `phasepair.py`; orbit R48M176, the linearization point of c48U):
1. Space–time strong vorticity residual R = ω_t + u·∇ω − νΔω of the orbit, as (k, m) harmonics at the 217 disc
   quadrature radii in the two windows of 789b (r < 5, r > 40; the sensitivity field is < 1 % between). rms
   ranges from 6.3e-3 at r = 1 (wall) to ~1e-4 at r ≈ 1.1–2 and ~2e-6 at r ≈ 43–45.
2. Per step, the source b_n = ⟨R(t_n + H/2), φ⟩ (quadrature weights; the export's energy mass equals the
   quadrature Gram to 1e-4, checked for m = 0, 1, 5), and δY_n = H M⁻¹b_n through the pivot-reduced mass.
3. Adjoint disc bars λ_{n+1} of one E-adjoint period seeded with E's left phase vector w_E (all 164 captured by
   hooking discT inside floqc.EmvT).
4. w_E·r = Σ_n Re⟨λ_{n+1}, δY_n⟩.

Results (raw packed coordinates, ‖w_E‖ = ‖v_E‖ = 1):
- w_E·r = −4.41e-8; per-step contributions ≤ 5.6e-10 (no single step dominates);
- w_E·v_E = −5.37e-5 (= γ in these coordinates);
- **coefficient of r along v_E: (w_E·r)/(w_E·v_E) = 8.2e-4**;
- scale of r itself (unpropagated, Σ H M⁻¹b_n): 1.39e-3; sum of per-step norms 1.40e-3.

Reading. In 785's split norm the extra term is κ|w·r|/(γ‖w‖) = 8.2e-4·κ, against ‖r‖ ≈ 1.4e-3 (before the
period's propagation gain, which only enlarges ‖r‖). So **max(‖r‖, κ|w·r|/γ) = ‖r‖ for κ up to ~1.7**: the
phase-adapted residual norm costs nothing. The 1/γ ≈ 1.9e4 worst case would have been 26× the residual. The
orbit's residual is not aligned with the period-sensitivity field, which is what one expects of a Newton-converged
orbit with a phase condition.

So the phase mode's non-normality (784) is absorbed by the split norm at no cost in Y. What remains in the phase
direction is the Z₂ component (785, item 3).

Caveats:
- Packed-coefficient norms (the same coordinates as γ = 5.37e-5, so the ratio is consistent).
- Windows only, though the field is < 1 % elsewhere.
- Orbit R48M176, not the refined f: same model, and its Y was 1.5e-5 (712).
- The wall-point residual (r = 1) is the largest single contributor to ‖r‖ but is weighted by the near-body lobe
  of the sensitivity field, so it is included, not dropped.
