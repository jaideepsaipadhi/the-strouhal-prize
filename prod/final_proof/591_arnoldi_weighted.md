# 591 — Weighted Arnoldi (exterior weight 0.01, conveyor to x≈400, 4 sweeps, 20 vectors, 113 min): not converging; the phase mode splits into two near-real Ritz values

Leading |μ| by k: k=9 0.993; k=11 1.056; k=14 1.029; k=17 0.999; k=20 0.943, 0.885, 0.882², 0.789², 0.710². The disc share is now 16–50%.

| μ (k=20) | residual | cos with phase mode |
|---|---|---|
| 0.9427 | 9.4e-2 | 0.994 |
| 0.8854 | 0.17 | 0.977 |
| 0.632±0.615i | 0.46 | 0.55 |
| −0.162±0.772i | 0.59 | 0.22 |

Two real Ritz values carry the phase-mode disc shape, and the leading value wanders between 0.94 and 1.06. The map is linear, so this is strong non-normality near the phase/amplitude pair. Their eigenvectors share the disc shape and differ in the exterior, as expected near a Hopf orbit. Spectral estimates of μ_a are not reachable this way, and they were never the certificate quantity: b = ‖(I−DΦ)⁻¹‖ is.

Next, use the block structure DΦ = [[A,B],[C,D]] with an outflow-only exterior D (588 Lemma 2). Then (I−DΦ)⁻¹ reduces to the disc Schur complement (I − A − B(I−D)⁻¹C)⁻¹, where (I−D)⁻¹ is a convergent Neumann series of exterior history convolutions. This cuts the Krylov dimension to the disc.
