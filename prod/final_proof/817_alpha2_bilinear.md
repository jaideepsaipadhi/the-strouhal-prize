# 817 — α₂ properly normalised over a 9-dim subspace: ≈ 2.1, not 10–12; the budget closes with margin ≈ 2

799–805 normalised each direction's projection by its own ‖D²[x,x]‖. That is the wrong quantity: Z₂_A is
sup_h ‖A·D²[h,h]‖/‖h‖², and the split bound gives Z₂_A ≤ σ_{k+1}·Z₂⁰ + sup_h (Σσᵢ²(vᵢ·D²[h,h])²)^{1/2}/‖h‖²,
so α₂ := sup_h σ-proj/‖h‖² ÷ Z₂⁰ with Z₂⁰ = sup_h ‖D²[h,h]‖/‖h‖² (both with the same input norm). Per-direction
ratios inflate wherever ‖D²[x,x]‖ happens to be small (a subspace optimisation pushed that ratio to 23.4 by cancelling
D², which is meaningless for Z₂).

Computed the full bilinear form on a 9-dim basis (E 1.000, 0.798, 0.815, 0.884; band 0.585, 0.571, 0.721; v₁, v₃):
D²[a,b] by polarisation of the source along stored linear trajectories, vᵢ·D²[a,b] for i = 1…6 through six adjoint
trajectories (z2bil.py, z2bilpost.py, D-norm on inputs and outputs). Over the subspace (20 Nelder–Mead restarts each):
  sup ‖D²[h,h]‖/‖h‖² = 6.30,   sup σ-proj/‖h‖² = 13.2   ⇒   **α₂ ≈ 2.1**.
(Diagonal per-direction values for reference: E 1.000 7.9, band 0.585 8.8 — in the old, inflated normalisation.)

Budget (803 accounting + 816 defect correction, factor 1.06 on Y and Z₂):
  2 · (3 + 0.03 + 1)·Y₀ · (3 + 2.1 + 2.4)·Z₂⁰ · 1.06² = 2·1.65e-4·352·1.12 ≈ **0.13** vs (1 − Z₁)² ≈ 0.28 (Z₁ small after
  correction) — **closes with margin ≈ 2.2** on these estimates.

Caveats (what certification still needs): the sups are over a 9-dim subspace, not all h (a certified Hessian bound per
vᵢ remains); σ₁₁ ≈ 3 is extrapolated (GKL to k ≈ 10); Z₂⁰ = 47 is itself a sampled sup; the defect-correction
transient constant; and the space-time DF evaluator for rigorous Z₁.
