# 700 — Lemma W's pressure commutator kills the gain. Replacement: iterated defect correction with the unweighted (pressure-free) bound M₀ = e^{∫sup S_eff}

## Near-wall profile of the weight (λ = 0.25 / 0.30, 120×144)
| r | 1.002 | 1.02 | 1.04 | 1.1 | 1.3 | 2 | 3 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|
| sup|∂_r ln w| | 761 | 48 | 25 | 11.5 | 4.5 | 4.0 | 1.8 | 0.9 | 0.5 | 0.1 |
| ·(r−1) | 1.3 | 1.0 | 1.0 | 1.2 | 1.3 | 4.0 | 3.9 | 3.9 | 4.6 | 2.0 |
Near the wall ln w ~ log(r−1) (|∂_r ln w|(r−1) ≈ 1): the wall singularity itself is benign (u_r = O((r−1)²), Hardy).
The problem is the bulk. |∇ln w| ≈ 1–4 over r ≲ 10, and it must be: a spread of ~10³ across the near-body
region forces |∇ln w| ≳ ln(10³)/5 ≈ 1.4.

## Why that is fatal
∫p u·∇w = ∫w p (u·∇ln w). Away from the boundary layer the linearised pressure is p ≈ −Ū·u, so C_p ≈ sup|Ū| ≈ 1.5–2,
and the commutator adds δλ ≈ C_p·sup|∇ln w| ≈ 3–7 to λ. That is worse than sup S_eff = 1.05–1.29.
The conflict is structural:
- a useful gain from 1.05 to ~0.3 needs a spread of 10²–10³;
- a commutator below 0.2 needs |∇ln w| ≲ 0.1, i.e. a spread ≲ e^{0.5} across the near-body region.
A vorticity-form weight has no pressure, but it brings |∇Ω̄| ~ 50 at the wall and the wall vorticity flux.
**Lemma W, as a route to a small M, is dead.** The weight computation stays as a diagnostic: λ₁ ≈ 0.17 is the
true transport-averaged energy growth rate.

## Replacement: iterated defect correction (no small M needed)
The unweighted energy identity has no commutator (∫p div u = 0): M₀ = exp(∫₀^T sup S_eff) ≤ e^{1.05·16.4} ≈ 3e7
(530's data). That is rigorous and resolution-free. Use it only on second-order quantities:
1. Column run v (SDC) with temporal defect d₁ = v̇ − A(t)v (off-node, from the collocation polynomial), ‖d₁‖ ≤ η‖v‖.
2. Solve the correction ė = A e + d₁ with the same stepper: ẽ, with defect d₂, ‖d₂‖ ≲ η‖ẽ‖ ≲ η²‖v‖.
3. Then v_exact = v − ẽ + ∫U(T,s)d₂ ds, so the residual error is ≤ M₀·T·η²‖v‖ ≈ 5e8·η².
Two levels need η ≲ 4e-6 for a 1e-2 relative error. Three levels (one more correction solve) need η ≲ 1e-4.
**Cost: ×2–3 column work. No new lemma.** The same M₀·(second-order residual) covers the loop-solve check (697) and
the G question: keep G full, so there is no truncation.
The spatial Galerkin residual (modes beyond MM, NTG) is not reached by defect correction. It stays with 530's
tail mechanism (R3), where tail modes decay on their own (νκ² > S_eff), and the cross-coupling is a Gronwall along the flow.

Next: measure SDC's off-node temporal defect η on a column (collocation polynomial from the M = 3 nodes, residual
at interior points). That decides 2 vs 3 levels.
