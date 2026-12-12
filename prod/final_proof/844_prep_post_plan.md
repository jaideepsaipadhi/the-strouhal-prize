# 844 — Γ's prep and post maps: the split, and the first piece (gal point evaluation and its transpose)

Reading couple.py (HMODE c, production): every way the exterior uses x̄ is through **point evaluations of gal's perturbation fields**:
- inflow ψ_k, ω_k at the 41 inflow nodes;
- nudging ω_k, ψ₀ at the nodes with x < X_N = 44;
- lateral nodes inside r < R: ψ_k, u;
- H-fit circles r ∈ {42, 45, 48} × 256 angles: ψ_k;
- Biot–Savart sources: ω_k on the 240 × 512 source quadrature (minus the part covered by W);
- the drag D (wall ψ_rrr).

Everything downstream acts only on those point values and on W's state y. That covers Biot–Savart sums, the H least-squares fit, lateral and nudging assembly, W, the trace extraction (9-point Chebyshev fit in r plus FFT in θ, blended with W in the strip) and closure rows A, B. All of it is affine in (point values, y) for fixed Ω.

Split for Γ and Γᵀ:
1. **gal side, explicit:** E: δc ↦ fields at points, and Eᵀ. *Done:* scripts/gal/gpts.py, dot test 3.6e-16 at tiny size. It is the same structure as 837's Fieldsᵀ. Production use must chunk the 1.2e5 BS quadrature points (memory).
2. **exterior side, jax:** prep (point values → W data d) and post ((point values, y) → g). Their transposes come from vjp, the same way as 843.
   - The W self-coupling through Biot–Savart of W's own vorticity (LAT ← BS(W)) adds a term to J_y. The production loop has it lagged by one round (WPREV). The true derivative has it implicit.
3. **Ω:** one input direction, as a column by FD of the full coupling (2 runs) or by jvp once 2 is in jax.

Then Γ = post_x + post_y·(−J_y⁻¹)·J_d·prep_x, and Γᵀ is its transpose, each factor available both ways.

**Check on production:** gpts.E(δc) against the production sampler w_s1.sample(c + δc) − sample(c), on the converged orbit's core, at points in the nudging zone, near the wake axis and off-axis (r 20–44), for k = 0, 1, 2. Relative agreement 2e-13 (ψ, k = 0), ≤ 1.4e-14 elsewhere. The point-evaluation side of Γ is exact and available both ways.
