# 827 — Tail certified (probabilistically): ‖A(I − P₉)‖ < 33.6 with failure probability ≤ 2.1e-3

Random-start GKL on B = A(I − P₉), seed 7. Top Ritz singular value by step:

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| σ̂₁ | 1.01 | 17.88 | 20.95 | 22.40 | 23.43 | 23.72 | 23.78 | 23.78 | 23.78 |

It is converged at **23.78**. The next Ritz values are 21.1, 19.5, …

Kuczyński–Woźniakowski bound, with n ≈ 44,700 and 1.648√n ≈ 348:
- For ‖B‖ ≥ 33.6 we need θ_k ≤ (1−ε)‖B‖² with 1 − ε = (23.78/33.6)² = 0.501, so √ε = 0.706.
- The failure probability is at most 348·e^{−0.706(2k−1)}: **8.8e-3 at k = 8, 2.1e-3 at k = 9**, 5.1e-4 at k = 10, 3.2e-5 at k = 12.

So ‖A(I−P₉)‖ < 33.6 holds except with probability 2.1e-3 over the start vector. The break-even for the split budget is 33.6, so the split closes.

Using the converged value as the tail rather than the certificate threshold:
  Z₂_A ≤ 1.06·√(338.4² + (23.78·60.9)²) = 1.06·1487 = 1576 → **2·Y_A·Z₂_A = 0.200 vs 0.28 (margin 1.40)**.

Remaining caveats on this link:
1. Inexact solves. Each A application is a Neumann solve stopped at tol 4e-3. The KW theorem is for exact Lanczos. The computed σ̂ is consistent across steps 6–9 to 4 digits, but a rigorous perturbation term isn't written.
2. The Hessian terms for v1–v9 come from 12-step Lanczos estimates of ‖H_i‖ (lower estimates of sup). Their tail is not certified either, though they are small next to the 1448 tail term.
3. Earlier links that are still open: the transient constant of (Aδ)^j, the deflated-block terms, and the space-time DF evaluator.
