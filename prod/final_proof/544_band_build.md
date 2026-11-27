# 544 — First build step: a localized band S, plus the coercivity checker on its complement (`band2.py`)

## Construction (R48M176 export: 177 radial dofs, m ≤ 256)
- **Radial profiles:** C¹ cubic bumps on adaptive knots, spacing Δr = π/(cov·κ_r(r)), with κ_r(r) = max over θ in N ∪ W of √(2(e + ρ₀)/ν).
  Each is LSQ-fitted into gal's radial basis, so the wall conditions are inherited.
- **Angular profiles:** periodic Gaussian bumps of width 0.6Δθ, spacing Δθ = π/(cov·κ(r, θ)·r), placed only where κ > 0, i.e. in N ∪ W.
- **e** = |∇U|/2 from the 530 field, max over time. **ρ₀ = 0.25.** **N** = r ≤ 10. **W** = x ≥ 0, |y| ≤ 8.
- **Dimension:** **1739 at cov = 1.0**, 3834 at cov = 1.5, against the semiclassical estimate of 1.2e3–1.8e3 (540). 102 radial knots, first spacings
  0.16, 0.22, 0.27, … at the wall.

## The check
The decay lemma needs q(y) = ν‖ω(y)‖² − ∫_{N∪W}(e + ρ₀)|u(y)|² ≥ 0 for every y that is G(L²)-orthogonal to S.
- **Operators:** G (velocity Gram), A (enstrophy), W (the potential form via FFT to physical space).
  - The coefficient forms match the physical quadrature exactly in a dot test: G 2.326474e6 = 2.326474e6, W 1.867866e5 = 1.867866e5.
- **Solver:** projected LOBPCG on Pᴴ(νA − W)P against G, with P the G-orthogonal projector off S.
- **Run 1** (no preconditioner, 8 vectors, 200 iterations): smallest Rayleigh values ≈ 2.6–3.5. **Not converged.** These are upper bounds on
  λ_min, so they are inconclusive. Low-κ passive-region fields have q ≈ 0⁺, so the true minimum is ≲ 0⁺.
- **Run 2** (block-per-m preconditioner (νA + G)⁻¹, 12 vectors, 150 iterations): stopped after 50 min with no result. The Python column loops,
  with a dense 4.5e4 × 1739 complex GS, are too slow.

## Status and next
The band dimension is confirmed in the predicted range, about 1.7e3. The coercivity verdict is open: the solver needs to be rewritten.
1. **Vectorize:** apply the per-m operators to the whole block at once (einsum over the block axis), and replace the dense GS by its sparse
   structure. S is sparse, with 3e7 nnz.
2. **Better test functions:** a deflation-free check by local problems. On each N ∪ W cell, minimize q over functions orthogonal to the local
   bumps (a small dense eigenproblem). By localization (IMS formula), the global q ≥ Σ local minima − (IMS gradient error ~ ν|∇χ|²). This replaces
   one 4.5e4-dimensional eigenproblem with many tiny ones, and it is also the form that becomes a rigorous lemma.
