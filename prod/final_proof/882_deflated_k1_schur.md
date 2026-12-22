# 882 — Deflating the k = 1 Schur operator: ‖I − PJ‖_{H¹} on |k| ≤ 2 goes 17.9 → 6.5 (GS) → ≈ 3.3 (40-dim deflation)

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

## Spectrum of M = A₁⁻¹C₁A₀₂⁻¹C₂ (40-step Arnoldi, H¹ inner product, reorthogonalised)
- Converged Ritz moduli: 1.663 ×2, 1.616, 1.406, 1.212 ×2, 1.163 ×2, then 0.868 ×2 and 0.80 ×2.
- So **eight eigenvalues have |λ| > 1**, and the rest of the spectrum does not drop quickly: the 9th and 10th are still 0.87.

## Deflated Gauss–Seidel PC (linear, with exact adjoint)
x₀₂ = P₀₂b₀₂, y = P₁(b₁ − C₁x₀₂), x₁ = y + V(I − H)⁻¹VᵀG·M y, where V is the 40-dim Arnoldi basis and H its Hessenberg matrix (Galerkin/FOM correction on the k = 1 Schur complement).
- Adjoint dot test: 2131.143353513 vs 2131.143353539.
- On the GS worst vector: 2.55.
- Power iteration: 2.31, 3.02, 3.20, 3.29 (still rising).

## Assessment
Deflating the 8 unstable eigenvalues of M is not enough. The non-normal remainder (ρ ≈ 0.87) still amplifies to O(3) in norm. The k = 1 sector needs an exact coupled inverse: block-tridiagonal-in-k LU with dense Schur complements (19,367² complex per harmonic, ≈ 3 GB in c64), or an equivalent. Neither fits next to the current per-k factors in 6.3 GB.

**Practical consequence: Z₁ < 1 with the exact-mean per-harmonic PC plus cheap coupling corrections is not reachable on this box.**

## Runtime notes
- The cloud environment restarted twice and killed the 2 h server build each time. Long-lived state is fragile here.
