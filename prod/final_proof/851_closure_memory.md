# 851 — Obstacle to the time-domain inverse (850): the r = R closure has full memory in time

## Structure of J that matters
gal's momentum linearisation (gal_jac._lin_momentum) is pointwise in time: Ω k-multiplier · δu + ν terms + products with the base fields (z, u_r, u_θ) at the time quadrature points. In θ that is exactly Ω M ∂_θ u + A(θ)u. This part steps.

The outer rows are different. Their B-part comes from `Closure.dense_blocks(k, Ω)` (the uniform-Oseen DtN), and it depends on k.

## Measurement (production M = 176, R = 48, Ω = 0.38316)
- Relative change of the stacked B-blocks: ‖B_k − B_0‖₂ / ‖B_0‖₂ = **0.990, 0.992, 0.992** for k = 1, 4, 10.
- Numerical rank of B_k − B_0 (relative to ‖B_0‖):

| k | > 1e-2 | > 1e-4 | > 1e-6 |
|---|---|---|---|
| 1 | 89 | 203 | 349 |
| 4 | 101 | 253 | 353 |
| 10 | 105 | 282 | 353 |

So the closure is a full-strength convolution in time on about 100 angular modes. It is neither weak nor low rank. A time stepper cannot treat it explicitly, or by waveform relaxation, without reintroducing exactly the exterior-memory problem the space-time form was chosen to avoid (840).

## Repair: keep the closure in frequency space, step only the interior (capacitance form)
Write J_K = J′ + E_R (B_k − B̄)·Tr, where:
- J′ is J_K with the closure B-part frozen to one k-independent B̄ (no memory, so it steps);
- E_R injects into the outer rows;
- Tr takes the (ψ⁽ᵈ⁾(R)) trace.

Then J_K⁻¹ = S′ − S′E_R (I + Δ Tr S′E_R)⁻¹ Δ Tr S′, with Δ = blockdiag_k(B_k − B̄). The capacitance system lives on the space-time **trace**: 4 × 353 × 21 ≈ 30k complex unknowns. It is solved by GMRES, each iteration costing one S′ application (a periodic IMEX march).

Unknowns that decide feasibility:
1. The iteration count of the capacitance GMRES. Δ is O(1) on about 100 modes per k, so this could be about 100 × (#k) in the worst case, or small if Tr S′ E_R is smoothing (likely for |m| large, where the DtN symbol ≈ |m|/R is k-independent anyway).
2. The cost of an S′ application: half-period march (space-time symmetry) × GMRES on I − Φ′ in about 27k spatial dimensions.

Honest status: Lemma A (850) still says that, with an exact periodic inverse, Z₁ is a tiny truncation quantity. The cost of applying that inverse on this box is now a nested Krylov (capacitance over periodicity over IMEX steps). On a large machine the same S is a single k-coupled factorisation. The math says Z₁ is not the wall; the computation of 𝒜 is.
