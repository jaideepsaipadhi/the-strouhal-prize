# 676 — Near the body the harmonic coupling is not perturbative: θ ≈ 6–51. 672's Neumann-in-E step fails

p3.py, inner disc r ≤ 12 (675's blocks), coefficient-ℓ² norms, D₁ deflated by its critical direction:
| ‖D_k⁻¹E_{k,k′}‖ | value |
|---|---|
| (1,0) | 37 |
| (1,2) | 51 |
| (2,1) | 14 |
| (0,1) | 6.2 |
| (2,3) | 12.9 |
| (3,2) | 6.6 |
An attempt to convert to the H¹-velocity norm failed: the GAL_R = 12 basis Gram matrix is singular (the lift
element / gauge functions), so those numbers are void. But the coefficient values are 6–51 even where no deflation
is involved ((2,1), (3,2)). A basis-conditioning distortion of 10–50× would be needed to bring them below 1.
That is implausible, and the physics agrees: in r ≤ 12 the shedding fluctuation is O(0.3–0.5)U in velocity and
comparable to the mean in shear-layer vorticity. The street is not a small perturbation of the mean flow there.

**Consequence.** On the inner disc the linearization must be certified as a COUPLED periodic operator. The
mean-flow splitting (672) cannot replace it there. It remains valid outside (θ is small where the street
amplitude has decayed, 637: ≤ 1% coupling in the far field).

## The irreducible computation, sized
Dense inner monodromy: state = inner disc (97 m × 61 radial = 5,917 complex). Ψ_in is a dense 5,917² matrix
(560 MB). Compute it by integrating the matrix variational equation over one period. With an implicit step, the
sparse LU of the inner operator (nnz ≈ 2.5e7) is applied to 5,917 right-hand sides: ≈ 3e11 flops per step, ×256
steps ≈ 8e13 flops ≈ 2–3 h on this machine, in checkpointed ≤ 10-min chunks. Then σ_min(I − Ψ_in) by dense SVD
(seconds), glued to the outer blocks by Lemma G.
Rigor additionally needs the time-stepping error of Ψ_in (a-posteriori: the variational equation's residual
through a stable step, standard for linear ODEs with a certified stability bound). That is the "stepper
validation" item, but now for a 5,917-dim LINEAR system, which is tractable, instead of the full nonlinear solver.

This is as far as the reduction goes: b = Lemma G[σ_min(I − Ψ_in) (dense, validated linear ODE),
outer blocks (Lemma C + far-field certificates), one-way couplings].
