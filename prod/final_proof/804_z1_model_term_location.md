# 804 — Where Z₁'s model term lives: in the deflated/bordered block, not in the amplified complement

The ε_model ≈ 0.043 in 792's Z₁ is not a generic operator error. It is |1 − μ_phase| for the discrete map:
the true phase multiplier is 1, the discrete one is 0.957 (759/766/784), because of the m = 0 edge closure
(Kelvin circulation lag; 780: cpladj map Rayleigh 1.02–1.04 on ẏ). So the dominant part of DF_true − DF_disc is
rank-one-like along the phase tangent ẏ ≈ v_E:
  Δ ≈ (1 − 0.957)·v_E ⊗ w_E/(w_E·v_E)  (spectral form).
- v_E is in the deflated set (Q's range excludes it exactly since 795's fix), so A_c Δ = A_c Q Δ ≈ 0 for this part:
  the amplified complement (σ up to 666) never sees it.
- In the bordered (θ, Ω) system the phase direction is closed by the Ω column c_Ω = −(2π/Ω²)ẏ(T) and the phase
  condition; the 0.043 enters only the bordered 1×1 block, as in 784–785.
So Z₁ ≤ (deflated-block term, O(0.043) as before) + (σ_{k+1} + α_{Z₁})·ε_rest, with ε_rest the model error
*off* the phase tangent (the spurious 1.676 pair and 0.967 pair are also deflated; what remains is truncation-scale).

Remaining risk: ε_rest is unmeasured. It has the scale class of the residual (m-, k-tails, interface), whose alignment
with v₁…v₄ was ~1e-4; if that carries over, (σ_{k+1} + α_{Z₁})·ε_rest ≈ 3·ε_rest, harmless for ε_rest ≲ 0.05.

Status of the split budget (803): Y and Z₁ sides both expected small; the quadratic side α₂ ≈ 12–15 puts the
whole condition at 0.26–0.31 vs 0.28. The decisive open number is α₂ (certified, over ~10 directions).
