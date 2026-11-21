# 467 — What rigour costs in the mid field (scoping, with budgets)

The mid-field comparison form (466) is

c_t(w) = ν|∇w|² + η∫U_x w² + ⟨u_w·∇Ω(t), w⟩, with u_w = BS(w·1_R) on the whole plane,

for R = [14, 97] × [−11.8, 11.8]. Today it is computed with three approximations:
- (a) fields sampled on an h = 0.25 midpoint grid;
- (b) midpoint quadrature;
- (c) Biot–Savart (BS) by zero-padded FFT, with padding factor 2.

## Error budget

Any perturbation δG of ∇Ω enters through the Schur bound:

‖u_w‖_{L²(R)} ≤ C_R‖w‖, with C_R = sup_x ∫_R dy/(2π|x−y|) = (2/π)[a asinh(b/a) + b asinh(a/b)] = **22.3**

where a and b are the half-sides of R. The bound is sharp in order, because the lowest modes have |ξ| ≈ π/L_x. So the error is E ≤ 22.3‖δG‖_∞.

The available margins are 0.0008 at rank 36, 0.002 at rank 40 and 0.0028 at rank 48. Hence:

- **‖δG‖_∞ ≲ 1e-4**, while sup_t|∇Ω| ≤ 0.51 in R. Harmonic sizes are 0.19, 0.12, 0.054, 0.024, 0.009, … for k = 0, 1, 2, …
  - So the fields must be essentially exact, at a relative accuracy of about 2e-4. Piecewise-constant cell fields are far too crude: |∇²Ω| ≈ 0.05 gives about 6e-3 at h = 0.25.
- **Biot–Savart.** The difference between torus and whole-plane BS is harmonic in R. Its size is of order (A_R/A_T)·‖w‖, so meeting 1e-4 needs padding factors of about 20–50. Not viable by brute force.

## Design that does close it

1. **Exact field values at Gauss nodes.** The sampler evaluates the orbit's own representation at any point. Use tensor Gauss quadrature on sub-rectangles of R.
   - The quadrature remainder for the smooth factor, (∇Ω)·b_k ∈ C^∞, can be bounded with derivative envelopes built the 465 way: the polar-cell polynomial-times-trig structure.
2. **Analytic BS of the basis.** For w = cos(k₁x̃)cos(k₂ỹ)·1_R, the whole-plane stream function is an explicit combination of log and arctan antiderivatives of trig functions. The products are integrated by Gauss rules adapted to the log singularity of ∇u_w at ∂R.
   - Alternative: change the mid-field basis to functions vanishing to second order at ∂R. That makes u_w C¹ up to ∂R, so plain Gauss converges spectrally.
3. **Remainder bookkeeping** in the same Young form as 464, plus the Biot–Savart-gain tail argument from 462.

## Why this gets built next to the validated integrator, not before it

The one-period validated integrator has to propagate exactly the same mid-zone operator, u_w·∇Ω with whole-plane BS, with rigorous enclosures. Items 1–2 are the integrator's mid-zone kernels. So they should be written once, inside the integrator, and the slow-space check reuses them.

The rank-36/40 continuous-time results in 466 stand as the Galerkin-level design target.
