# 709 — Energy growth lives in few directions: Weyl count of the instantaneous energy operator. Lemma Q and what it buys

## Fact (computed, semiclassical)
Energy identity: d/dt‖u‖² = 2⟨u, 𝓗(t)u⟩, with 𝓗(t) = ν′Δ + S_eff(x,t) (Dirichlet at the wall; Hardy share already in S_eff; ν′ = ν/2).
2D Weyl: #{eigenvalues of 𝓗 above δ} ≈ (1/4π)∫(S_eff − δ)₊/ν′ dx (lyapw.npz fields, 48 snapshots, max over t):
| δ | 0 | 0.02 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|---|
| N_δ | 189 | 103 | 60 | 35 | 15 |
(S_eff > 0.1 only on an area of 87; the δ = 0 count is the far-field strain ~0.01 spread over the whole disc.)
**Above a rate of 0.05, energy can grow in at most ~60 directions at any instant**, against ~6e3–2e4 dofs. The crude
e^{σT} (σ = 1.05) treats every direction as if it sat at the top rate.

## Lemma Q (finite-rank energy growth)
With P_δ(t) the spectral projector of 𝓗(t) onto (δ, σ] (rank N_δ):
  ‖U(T,s)u‖² ≤ e^{2δ(T−s)}[‖u‖² + 2σ∫_s^T e^{−2δ(t−s)}‖P_δ(t)U(t,s)u‖² dt].
So ‖U(T,s)‖² ≤ e^{2δ(T−s)}(1 + 2σ‖G_s‖²), with G_s: u ↦ P_δ(·)U(·,s)u, a map into L²(s,T; ℝ^{N_δ}).
- For s = 0, G₀ is read off the dense forward columns we compute anyway (project each stored trajectory on the N_δ
  eigenvectors at ~30 time samples), and its stepper error goes through Lemma S as a small self-consistent correction.
  **No extra runs.**
- For s > 0, G_s needs U(t,s) from s. With an adjoint this costs N_δ·(time samples) adjoint vectors (60 × 16 ≈ 1e3 backward
  periods), not N dense adjoint columns (6e3). That cuts the bootstrap part of 708 by ~6×: **360 → ~250 CPU-h**.

## Where this could go further (not proved)
A contraction certificate for Ψ on the complement of a moderate subspace V would replace dense columns there:
‖Ψu‖² ≤ e^{2δT}(1 + 2σ g_V²)‖u‖² for u ⊥ V, with g_V the norm of G restricted to V^⊥. This needs δ < 0 (strict
dissipation), and the count of eigenvalues above −δ is large (δ = −0.05 gives ~1.5e3–2e3, because the whole disc has
weak dissipation at large scales). So it would give a dense block of ~2e3 instead of R3's ~6e3 real (×3), if g_V can be bounded.
g_V couples the complement into the growing directions through time, which is the same circularity as before. **Open.**
Next concrete step: the eigenvectors of 𝓗(t) at the 48 snapshots (sparse Schrödinger-type problem on the lyapw grid, 60 per
snapshot), so that G₀ can be assembled from the dense columns.
