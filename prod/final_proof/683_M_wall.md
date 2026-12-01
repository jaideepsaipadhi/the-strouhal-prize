# 683 — Trying to avoid M: the HB→period-map conversion loses a factor that only a long-time propagator bound recovers

## Short-window variant (no M)
In 681, average v(0) = U(T,t)v(t) only over t ∈ [T − δ, T] instead of [ε, T]. Then only the SHORT propagators
U(T,t), T − t ≤ δ, enter, and Gronwall gives ‖U(T,t)‖ ≤ e^{sδ}. Result:
  b ≤ 1 + e^{s(ε+δ)}·‖𝔏⁻¹‖/√(εδ).
Optimal at ε = δ = 1/(2s): b ≤ 1 + 2e·s·‖𝔏⁻¹‖ ≈ 1 + 10.9‖𝔏⁻¹‖ (s ≈ 2).

## How loose is that? Modal calibration
For a Floquet mode μ = e^{λT} near 1: (I − Ψ)⁻¹ ~ 1/|1 − μ| ≈ 1/(|λ|T), while ‖𝔏⁻¹‖ ~ 1/|λ|. So the TRUE relation is
b ≈ ‖𝔏⁻¹‖/T = 0.061‖𝔏⁻¹‖. Lemma P with M gives 0.33‖𝔏⁻¹‖ (5× loose). The short-window variant gives 10.9‖𝔏⁻¹‖
(180× loose). P′ (682) is similar. At the measured b ≈ 9.4 (so ‖𝔏⁻¹‖ ≈ 150), 180× is fatal. 5× is borderline
(b ≲ 50, budget ~25).

**Conclusion: any argument that converts an L²-in-time inverse bound into a pointwise-in-time one without knowing
the propagator over O(T) loses ~T/δ·e^{sδ}.** Lemma P's M is exactly the missing long-time information. There is no
free lunch: either certify M (a long-time propagator norm), or certify Ψ itself.

## Honest options
1. **Dense near-body propagator** (disc + envelope strip, n ≈ 6e3, ~6 h): gives Ψ, hence b directly (σ_min(I − Ψ) by
   dense SVD with a validated-ODE error bound). M is then not needed at all. This is the computation 679 sized.
2. **NK in harmonic-balance form for the linear part:** use ‖𝔏⁻¹‖ directly as "b" in an NK posed on L²_per(0,T;X) and
   bound the nonlinearity there. 530 rejected space-time NK because of the time tail of Z₂ (products of harmonics
   cascade to high k). But with the k-decay measured here (A_q drops ×370 per q), the time tail may now be controllable.
   That is a reformulation question worth one more look.
3. Weighted (Lyapunov) norm making U contractive: computing it is equivalent in cost to 1.
Recommendation: look at 2 first (it is pure mathematics); fall back to 1.
