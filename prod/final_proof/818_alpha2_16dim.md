# 818 — α₂ on a 16-dim subspace: 3.95 (up from 2.1 on 9 dims) — not yet converged in the subspace size

Basis enlarged to E 1.000/0.798/0.815/0.884, band 0.585/0.571/0.721/0.777/0.773/0.609, v₁…v₆ (BIG=1 in z2bil.py,
z2bilpost.py; 136 bilinear pairs, six adjoint functionals):
| subspace | sup ‖D²[h,h]‖/‖h‖² | sup σ-proj/‖h‖² | α₂ |
|---|---|---|---|
| 9-dim (817) | 6.30 | 13.2 | 2.09 |
| 16-dim | 10.59 | 41.8 | **3.95** |
Both sups grow; the projection sup grows faster because the added inputs include v₂, v₄, v₅, v₆ themselves.

Budget with α₂ = 4: 2·(4·Y₀)·((3 + 4 + 2.4)·47)·1.12 ≈ 0.16 vs 0.28 (margin 1.7). If the full-space α₂ were 6–8:
0.19–0.22, margin 1.3–1.5. Still closing, but the margin is being eaten as the subspace grows; the certified
Hessian sup (Lanczos on hᵀH_{vᵢ}h per vᵢ, over all h) is now the item that decides it.
