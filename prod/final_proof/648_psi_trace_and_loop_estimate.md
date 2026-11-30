# 648 — ψ trace of the far-field block at the cut, and a first loop-gain estimate (risk flagged)

trace.py (PH+WB, dx=2, dy=0.75, k=1): operator f ↦ ψ_F on the strip x ∈ [100,102], with f in W-L² and the
trace in discrete L², through the full far-field solve (A_tr, (I+T_p)⁻¹, Δ⁻¹):
**‖ψ_F|strip‖ / ‖Wf‖ ≈ 3.8** (power iteration); max |ψ| on the strip ≈ 0.58 for the worst unit forcing.
Note the box's own ψ boundary condition at x = 100 shapes this trace. In the coupled problem the trace is set
by the disc side as well, so 3.8 is a box number, not the final coupling constant.

## Crude loop gain (indicative, to see whether this is a risk)
g ≈ ‖L_D⁻¹‖ · sup|∇Ω_D| on the disc-side wake near the cut · ‖∇ψ_F‖ (trace → disc) · ‖C_FD‖‖L_F⁻¹‖-normalised.
With ‖L_D⁻¹‖ ~ b_D·T ≈ 160, |∇Ω_W(x≈95)| ≈ d/b² ≈ 0.01–0.05 and ‖∇ψ_F‖ ~ 3.8/b ≈ 1 per unit forcing,
g comes out O(1). **That is not small.** The reason is structural: a cut at x = 100 runs THROUGH the wake, where
the operator is continuous across the cut. A sharp Schur split there sees the full local production coupling twice.

## Better architecture (to do next)
- **Overlapping split**: start the far-field box at x = 60–70 while the disc block keeps its outflow at 100.
  Vorticity transport is upwind (e^{−25Δ} upstream), so the only feedback is Biot–Savart from x ≥ 100 back onto
  production at x < 60–70. Wake-scale ψ modes contract by e^{−Δ/b} ≈ e^{−30/4} ≈ 5e-4. The low-η (dipole) part
  decays like Δ⁻², ≈ 1e-3.
- In other words, use upwinding: treat the coupled operator as block lower-triangular plus a small Biot–Savart
  upper block, rather than a sharp Schur cut. Then b ≈ max(b_D, b_F) + (small)·b_D·b_F.
Needs: the far-field certificate on [60, 1000] (cheap: same code, R0 = 60) and the disc-side production norm
restricted to x ≤ 60–70.

## Addendum: far-field box from x = 60
cert.py, PH+WB, dx=2, dy=0.75, k=1 on [60, 1000]: estimate 159.9, **CERTIFIED ‖𝓛₁⁻¹‖ ≤ 160.5** (vs 158.5 from 100).
Moving the cut upstream by 40 costs ~1%. The overlapping split is affordable on the far-field side.
