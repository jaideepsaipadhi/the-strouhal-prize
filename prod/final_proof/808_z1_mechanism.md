# 808 — Why Z₁ is O(1) here, and the only two ways it can be made small

## Mechanism (exact algebra)
Let Ψ'_d be the computed Schur map and Ψ'_t the true one; δ = Ψ'_t − Ψ'_d, A = (I − Ψ'_d)⁻¹ on the complement.
Then I − Ψ'_t = (I − Ψ'_d)(I − Aδ), so Z₁ = ‖Aδ‖. If the closure error is *relative to the map output*,
δ ≈ ε·Ψ'_d on the amplified inputs, then Aδ ≈ ε·AΨ'_d = ε·(A − I), whose norm is ε·(σ₁ + 1) ≈ 667·ε.
So any error that scales with the one-period output is multiplied by σ₁: Z₁ < 0.2 needs ε ≲ 3e-4. 807's lagged–inline
gap is ε ≈ 0.3–1.5 % on v₁…v₆, i.e. 10–50× too large if the true defect is of that size. The partial saving from
807 (σ-projection / ‖δh‖ ≈ 10 instead of 666, i.e. the defect is ~98 % orthogonal to the top inputs' images) only
helps the σ₁ part; the σ_{k+1}·‖δh‖ part (≈ 3 × 0.5) already exceeds 1.

## What the defect is
Both closures are consistent discretisations of the same continuum coupling; at the periodic fixed point the records
are exact. The difference between their linearisations is therefore a time-splitting (lag) error of the disc–edge
coupling, O(Δt) in the lagged sweep. It is not a truncation-scale (small-scale) error: it acts on the m = 0 edge
channel, which the large-scale amplified inputs drive hardest (Ψ' gains 16–61). That is why, unlike the residual
(alignment 5e-5), it is not orthogonal to the amplified directions.

## The two ways out
1. **Higher-order coupling in time.** Since the lag error is O(Δt), Richardson extrapolation of the *linearisation*
   between Δt and Δt/2 (A built from 2Ψ'_{Δt/2} − Ψ'_{Δt}) makes δ = O(Δt²): a factor ≈ 1/(c·Δt) reduction,
   to be checked by measuring the lagged–inline gap at two Δt (it must halve). Cost: rebuilding the base-orbit tables
   (c48U.bin) at NST×2 — the expensive step, but done once.
2. **Remove the lag from the formulation**: make the m = 0 edge data part of the NK unknown with its exact (implicit)
   equation instead of a lagged record — then δ is pure discretisation (Δt^p, small-scale), like the residual. 767–779
   found explicit inline closures unstable, but in the NK setting stability of the sweep is irrelevant: only the
   linear operator's inverse matters, and that is computed by GMRES/Neumann on the bordered system anyway.
Route 2 is the structurally correct fix (it turns Z₁'s model term into a truncation term like Y₀); route 1 is the
cheaper numerical patch. Either is needed: with the current lagged closure the NK budget cannot close.
