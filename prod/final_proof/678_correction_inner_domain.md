# 678 — Correction to 675–677: the "inner disc" model was actually on [1, 100]; redone on [1, 12]

**Error.** p2.py built the core with gal_jac.State(K, M, nj), whose synthetic basis is uniform_geometric(E) on the
default [1, 100] regardless of GAL_R (nodes 1, 1.59, 2.52, …, 63.2, 100). The least-squares fit of the orbit used
r ∈ [1, 12] only, so the model of 675–677 was: the orbit's perturbation on r ≤ 12, the minimal-norm (≈ zero)
perturbation beyond (potential-flow base only, no wake), a coarse mesh out to 100, and the gal_bc closure at 100.
16 of 41 basis functions vanish on [1, 12] (found via the Gram matrix in /tmp/gram.py).
Consequences:
- 675's singular values and 91× gap, and 676's θ values, are for that hybrid model, not the r ≤ 12 disc.
- 677's monodromy (phase mode 1.038, slow pair 0.828 − 0.176i, 0.905 mode, the |μ| ≈ 0.83 ring) is likewise for the
  hybrid. The "reflection" explanation of the ring is withdrawn: closed-streamline trapping in the recirculation
  bubble, or under-resolution of the coarse outer elements, are equally possible. The qualitative facts (phase and
  slow pair reproduced at the few-% level) survive as statements about that model only.
- 674's reduction argument is unaffected; only these numerical illustrations change.

**Redo on the true inner domain** (p2b.py: gal_core.make_basis(6, 8) under GAL_R = 12, nodes 1 … 12, n = 37;
orbit fit residual 9.8e-5; |m| ≤ 48, bm = 24, N = 3,589):
| k | σ₁ | σ₂ | σ₃ … σ₆ |
|---|---|---|---|
| 0 | 9.1e-3 | 1.6e-2 | 3.0e-2, 4.4e-2, 4.5e-2, 5.3e-2 |
| 1 | **3.2e-3** | **3.6e-2** | 3.9e-2, 5.1e-2, 5.4e-2, 5.7e-2 |
| 2 | 4.8e-2 | 5.3e-2 | 5.7e-2, 6.0e-2, 6.1e-2, 6.3e-2 |
The rank-1 critical direction at k = 1 is confirmed on the correct domain: an 11× gap, after which D₁ sits at the
D₂ level. (Coefficient norms; ratios only.)
The monodromy of 677 must be recomputed on this core (N = 3,589, ~2 h).
