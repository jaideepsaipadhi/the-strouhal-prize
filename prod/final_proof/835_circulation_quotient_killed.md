# 835 — Hypothesis killed: A's amplification is not the total-circulation invariant

Idea: in the true exterior flow, total perturbation circulation is conserved (Kelvin), so M has an exact invariant. NK should be posed on the zero-circulation slice, the same way the phase condition is. If σ₁ = 666 came from this near-neutral direction, quotienting it out would collapse ‖A‖, and with it the Kelvin hypersensitivity.

Evidence for:
- The top inputs carry large circulation. The disc readout Γ(R)/|Y| is 8–25 for v1–v3, against about 1 for v6 and v7.
- ℓ(v_i) = GT0 (disc readout − annulus + own strip inventory) is −25, −23, −48, −12, −10 for v1–v5, against 0.07–0.24 on random D-unit vectors (circ.py, m0frac.py).

Test (circproj.py):
- The D-norm representer g of ℓ, via jax.grad of GRd_j plus the strip masks, was checked against direct evaluation (620.9144 both ways).
- Then ‖A P v‖ with P = I − ggᵀ.

Result:
- |⟨g, v1⟩| = 0.357, so only 13 % of v1's energy is along g.
- **‖A P v1‖/‖P v1‖ = 627.6** (σ₁ = 665.8), and P A P v1 has the same norm.

The large ℓ values reflect a large functional norm (ℓ is an area integral), not alignment. Removing the circulation direction leaves the transient growth intact. The amplification is the physical 17×-per-period non-normal growth (m = 0/m = 1 mixed, 0.65 m = 0 in v1), not a conservation-law singularity.

Constraint logged: no symmetry or invariant quotient reduces σ₁. The Kelvin hypersensitivity is genuine transient amplification of the edge swirl. Z₁ needs an accurate interface value (834), and there is no shortcut.
