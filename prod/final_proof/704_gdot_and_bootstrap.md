# 704 — ġ is not small (g vanishes at the nodes and oscillates inside each step): with crude M₀ the stiff split alone does not close. The quantity that matters is M_T = sup_s‖U(T,s)‖, and it can be bootstrapped from the numerics without M₀

## Measured (Lobatto 5, K=7, H=0.1; relative to ‖p‖_E; s = .25 / .75 of the step)
| τ | t | ‖d‖_{V′} | ‖g‖_E | ‖ġ‖_{V′} | ‖Bg‖_{V′} |
|---|---|---|---|---|---|
| 0.25 | 0.8 | 2.0e-4 | 6.5e-6 | 7.9e-6 | 5e-7 |
| 0.25 | 3.0 | 5.8e-4 | 1.6e-5 | 1.4e-5 | 3.4e-7 |
| 1 | 0.8 | 2.0e-4 | 1.6e-6 | 7.6e-6 | 2.3e-7 |
| 1 | 3.0 | 5.8e-4 | 4.1e-6 | 5.9e-6 | 9.3e-8 |
- Bg is small (1e-7).
- ġ ≈ 30‖g‖ ≈ ‖g‖/(H·Δs). d vanishes at every collocation node (node residual ~1e-8), so g = R_τ d does too, and g changes
  sign inside every step.
- Integrating by parts per step (g = 0 at the step ends) gives back ∫U A g: circular, it only trades ġ for A g.
- With M₀ = 3e7 every remaining term is M₀·T·O(1e-5 – 1e-7) ≈ 50–5000. **703's "two levels" estimate was too optimistic.**

## What actually needs to be small: M_T, not M₀
All error terms have the form ∫U(T,s)(…)ds, i.e. the propagator to the final time only. With M_T ~ M_true ~ 1e2
(transient growth, not the energy bound), M_T·T·‖g‖_V ≈ 1e2·16·1e-5 ≈ 2e-2 per column. **No correction levels needed.**

Bootstrap (no M₀): let Ũ(r,s) be the numerical propagator from a start-time grid {s_k} (dense forward runs, all r ≥ s_k
recorded), m̃ = sup_{k, r≥s_k}‖Ũ(r,s_k)‖, and η_op the operator-level relative defect (sup over data, in the norm the
error equation is closed in). Then
  U(T,s_k) − Ũ(T,s_k) = ∫_{s_k}^T U(T,r)δ(r)dr, ‖δ(r)‖ ≤ η_op m̃ ‖x‖, so **M_T ≤ m̃·e^{1.05Δs}/(1 − T η_op m̃)**
(gaps between grid starts covered by the crude rate over Δs only). With m̃ ~ 1e2, η_op ~ 1e-5: T η_op m̃ ≈ 0.016.
Cost: dense forward runs from K starts: ~K/2 extra periods per column (K = 8 gives ×4). Alternatively one dense **adjoint**
pass backward from T gives U(T,s)* for all s at once (×1), at the price of writing the adjoint disc solver.

## Remaining technical point
δ is controlled in V′ (stiff part) but M_T is an E→E bound. Closing ∫U(T,r)δ needs either
(a) a V′→E smoothing bound for U(T,r) on short intervals: parabolic, ‖U(r+ε,r)‖_{V′→E} ≲ ε^{−1/2}e^{1.05ε}, standard;
    the integral of ε^{−1/2} is finite, so this is the Lemma P structure with M_T in place of M (681); or
(b) the E-norm of the defect directly, which is ~1e-1 (stiff) and useless.
(a) is a short standard lemma. That makes Lemma P (681) close **with M := M_T obtained by the bootstrap**. The old
"long-time propagator bound" obstruction becomes a computation: dense forward runs from K start times plus one
fixed-point inequality.
