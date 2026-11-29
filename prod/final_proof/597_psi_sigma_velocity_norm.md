# 597 — σ_min(I − Ψ) in the velocity norm, phase projected: still falling at k=16 (0.282, so 1/σ ≥ 3.5). b is not established.

The Arnoldi run on Ψ was resumed from k=8 to k=16 (NIT=4, NPER=5, ~940 s per vector). gsig.py whitens with the G (velocity, mass-matrix) Gram matrix of the Krylov basis. It then projects out the exact phase mode on the input side; the Krylov span captures the phase mode to 0.998. Finally it takes the SVD of R(Ĩ−H̃)R_k⁻¹P.

| k | σ_min (G, phase projected) | 1/σ |
|---|---|---|
| 8 | 0.756 | 1.32 |
| 9 | 0.706 | 1.42 |
| 10 | 0.635 | 1.58 |
| 11 | 0.577 | 1.73 |
| 12 | 0.527 | 1.90 |
| 14 | 0.497 | 2.01 |
| 15 | 0.395 | 2.53 |
| 16 | **0.282** | **3.54** |

- The 0.272 coefficient-l2 value in 596 was mostly a scaling artefact. In the G norm, the k=8 value is 0.756.
- σ_min is **not converging**, and the drop got larger at k=15–16. A Krylov σ_min only bounds the true one from above, so all we have is b ≥ 3.5, and the true b may be much larger.
- Weakest direction at k=16: 57% of its energy at 10<r<30 and 24% at 30<r<44, spread over m=0..5 with no dominant m. This is near-wake structure.
- The spurious Ψ eigenpairs −1.064±0.698i and −0.068±1.190i are now converged (residuals ~1e-3). They are genuine eigenvalues of the Schur complement at μ=1 (|1−μ| ≥ 1.5), so they are harmless for S.
- The Ritz values nearest 1 keep moving: 0.917±0.15i (k=11), 0.787±0.12i (k=12), 0.872±0.20i and 0.850 (k=16). That points to a band of slowly decaying near-wake directions, not a single isolated amplitude mode.

## Assessment
I can't yet tell whether S has a finite inverse bound of modest size on the phase complement. The trend suggests a cluster of near-wake directions with small |1−μ|. Under strong non-normality those can give a large ‖S⁻¹‖. Plain Arnoldi without restarts is the wrong tool for a σ_min that is still moving: each new vector costs 16 min and we have no adjoint.

## Next
- Find the mechanism of the slow near-wake directions analytically: a perturbation advected through 10<r<48 at the local wake speed, with residence time vs T. If the residence time is a few periods, I − Ψ is genuinely close to singular there, and the fix is a better splitting (move R_c inward), not more vectors.
- Then run Krylov restarted on the σ_min vector to confirm the limit.
