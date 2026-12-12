# 843 — The W exterior in jax: residual reproduced, exact tangent and transpose (first piece of Γ)

scripts/a412/wjax.py:
- execs w_s3 up to its outer loop under the production env (/tmp/cplW176d/wenv.json, WARM = the converged dump w.npz; n = 11,193 nodes, KW = 6);
- rebuilds the full W residual F_W(y; d) in jax.numpy with the sparse operators as BCOO.

The unknowns y are φ, W (real), and a_k, ψ_k for k = 1..6 (complex), 26n ≈ 2.9e5 reals. The data d are:
- inflow φ_in, W_in, ω_in,k, ψ_in,k;
- lateral Biot–Savart data φ_y and ψ_k;
- nudging W_g and ω_k.

Faithfulness checks:
- **Mean rows** use w_s3's assignment semantics (R1/R2 overwritten per BC set, as in solve_mean's residual).
- **Street rows** use rowreplace's *additive* semantics (overlapping BC sets sum) with assigned right-hand sides (street_rhs). The x = X_K street/off-street interface depends on this.
- **Residual at the converged production dump:**
  - mean: R1 7e-13; R2 2.9e-3 raw, which is ≈ 1e-7 after the x² row scaling, the same as w_s3's own RESID diagnostic;
  - street: all ψ_k and a_k rows ≤ 2e-13.

Tangent and transpose (wjax_test.py):
- jax.linearize gives J_y and J_d (8 s to build).
- **JVP vs central FD, relative 1.4e-13.** F_W is at most quadratic, so central FD is exact up to rounding.
- **Transpose dot test** ⟨w, J_y δy⟩ = ⟨J_yᵀ w, δy⟩ in the real inner product: exact (−2.762396475164e5 both ways). The convention is J_yᵀ w = conj(vjp(conj w)).

Remaining pieces of Γ = ∂g/∂x:
1. The tangent W solve δy = −J_y⁻¹ J_d δd, and its transpose. GMRES preconditioned by the existing block LUs: the mean Newton J and the six street LUs.
2. **prep** x ↦ d (gal sampling at inflow and nudging nodes; Biot–Savart lateral data from gal plus W vorticity) and **post** (y, x) ↦ g (exterior traces at r = 48 → closure rows). Both are linear in their arguments apart from the BS self-coupling through W. Tangents and transposes are explicit.
3. Ω-dependence (κ_k, Φ_k, ikΩ): one extra input direction, by jvp in Om.
