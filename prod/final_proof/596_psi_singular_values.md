# 596 — Ψ is not the Floquet map; the right quantity is σ_min(I − Ψ). An 8-vector Krylov estimate: phase direction σ = 0.061; next σ = 0.272.

## The |μ| > 1 Ritz values of Ψ are not instabilities
The Arnoldi run on the converged Ψ (NPER=5, NIT=4) was stopped at k=8 by a session end. Its top Ritz values are:
- −1.057 ± 0.685i, with |μ| = 1.26 and residual 0.11;
- ±1.206i (residual 0.07);
- 0.872 (residual 0.21).

The two complex pairs live at 30<r<44 (57–62% of the energy) and are m=1/m=0 dominated: interface modes of the disc–exterior exchange.

This is **not** a contradiction. Ψ = A + B(I−D)⁻¹C is the Schur complement *at μ = 1*. Floquet multipliers solve det(μ − A − B(μ−D)⁻¹C) = 0, so eig(Ψ) ≠ multipliers away from μ = 1. Only I − Ψ = S matters: the NK constant is b = ‖S⁻¹‖ on the complement of the neutral (phase) direction. Arnoldi eigenvalues of Ψ were the wrong lens, just as for the full map.

## Singular values of I − Ψ on the Krylov space
With (I−Ψ)V_k = V_{k+1}(Ĩ − H̃), and coefficient-l2 norm:

  σ = 6.35, 2.35, 2.10, 1.75, 0.94, 0.78, **0.272**, **0.061**

- σ = 0.061: its right singular vector has G-cosine 0.948 with the exact phase mode, so this is the neutral direction. It should be 0; 0.06 is consistent with the ~2% map error (595).
- Next is σ = 0.272 (cosine 0.29 with the phase mode), giving **1/σ ≈ 3.7** on the complement. The amplitude mode (μ_a ≈ 0.8) in a normal setting would give σ ≈ 0.2, i.e. 1/σ ≈ 5.

## Caveats (why this is not yet b)
1. A Krylov σ_min is an upper bound on the true σ_min, so 3.7 is a **lower** bound on b. Eight vectors may not contain the worst direction; the amplitude mode is not clearly resolved.
2. The norm is coefficient l2, not the certificate's L²/H¹ velocity norm. That changes the constant, not its finiteness.
3. The phase direction must be projected out exactly (Poincaré condition), not by discarding the smallest σ.

The earlier b ≈ 300 (L²), built from μ_a via the old maps, does not survive. Those maps missed their eigenvector by 10–47% (571–573), and the eigenvalue was never the right quantity under this non-normality. The direction is encouraging, but the number is not established.

## Next
- GMRES-type σ_min estimation on S with more vectors and the G (velocity) norm, with the phase direction projected exactly.
- Restart with a start vector rich in the amplitude mode, e.g. the 0.872 Ritz vector.
