# 826 — Certifying the tail σ < 33.6: a Kuczyński–Woźniakowski randomized Lanczos certificate

Deterministic routes fail:
- The Frobenius bound is swamped by the O(1) bulk.
- The Halko–Martinsson–Tropp probe bound picks up a factor of √n ≈ 210.
- The Neumann series doesn't contract because of the transient growth.

The usable tool is Kuczyński–Woźniakowski (1992). Take Lanczos on a PSD operator C of dimension n, started from a uniformly random vector. After k steps its top Ritz value θ_k satisfies
  P( θ_k < (1−ε) λ_max(C) ) ≤ 1.648 √n · e^{−√ε (2k−1)}.

Apply it to C = Bᵀ B with B = A (I − P₉), where P₉ is the orthogonal projector onto the step-15 right Ritz vectors v1–v9. Then ‖B‖ ≥ σ₁₀(A) and ‖B‖ bounds the tail factor of the split, since the Hessian terms used exactly v1–v9. GKL on B is Lanczos on C.

Numbers: n ≈ 44,700, so 1.648√n ≈ 348.
- With k = 10 and ε = 0.53: failure probability ≤ 348·e^{−0.728·19} ≈ 3.4e-4.
- Certificate: ‖B‖ ≤ θ₁₀^{1/2} / √0.47 = 1.46·σ̂₁. It certifies σ_tail < 33.6 if the top Ritz singular value after 10 steps is σ̂₁ < 23.0.
- From a random start σ̂₁ converges from below, but the bound already accounts for that. If σ̂₁ comes out around 20–23, it certifies.

Caveats to carry:
- Inexact applications (Neumann tol 4e-3 on each solve). This needs a perturbation term of order tol·‖A‖² in θ; to be bounded separately.
- The start vector is the projection of a Gaussian onto range(Pp) ∩ v₉^⊥. Uniform on that subspace up to the non-commutation of Pp and P₉, which is tiny since the v_i lie in range(Pp).

Running: scripts/a412/gklr.py, seed 7, NS=12, checkpoint /tmp/gklr.npz.
