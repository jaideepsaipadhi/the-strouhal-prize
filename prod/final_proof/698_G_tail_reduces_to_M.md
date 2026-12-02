# 698 — The G-tail lemma, attacked: G is "rank 64 + algebraic tail", and every rigorous closure in 697 multiplies by the same constant M = sup‖U(t,s)‖

## 1. Exact split of G_T (boundary tables → y(T), zero data)
Lift the row-A data harmonically: ψ_L(r,θ,t) = Σ_m q_m(t) φ_m(r) e^{imθ}, φ_m = (r^m − r^{−m})/(R^m − R^{−m})
(harmonic, zero at r=1). ψ_L has zero vorticity. Its only defects are
(i) the wall slip ∂_rψ_L(1) = 2m q_m/(R^m − R^{−m}) ≲ 2m·48^{−m}|q_m| (negligible), and
(ii) the production −u_L·∇Ω̄ in the vorticity equation.
Hence
  **G_T q = Lift(q(T)) + ∫₀^T U(T,s)[−u_{L(s)}·∇Ω̄(s)] ds + O(48^{−m}).**
The first term depends only on q(T): **exactly rank 64 (complex)**, no tail.

## 2. The integral term has an algebraic, not exponential, tail in m
|u_L| ≤ m|q_m|(r/R)^{m−1}/R. So for large m the forcing sits in the outer layer of width R/m, where it meets ∇Ω̄.
- Upstream and lateral arcs: the flow is irrotational, so ∇Ω̄ ≈ 0 and the forcing is negligible.
- Wake arc: ∇Ω̄ is O(0.05) at r ≈ R, and the layer is outflow. Forcing made there is carried out in time ~(R/m)/U, so
  its contribution at T is of size |∇Ω̄|·|q_m|·(R/m)·√(layer area) ~ m^{−3/2}|q_m|.
That matches the steady, plateau-free decay of the rankG sketch (697). **A rigorous rank-r truncation of G gives an
algebraic tail, not an exponentially small one.** With the 14× NK margin a crude tail might still close, but it has to
be multiplied by the propagator.

## 3. The common factor
Each rigorous closing step in 697 bounds a computed residual or tail through ∫U(T,s)(…)ds:
- the G truncation tail (§2);
- an a-posteriori check of the loop solve (I − L)u = w: one extra disc run + flush per column, residual ρ, then
  error ≤ ‖(I−L)⁻¹‖·ρ, and ‖(I−L)⁻¹‖ ≤ … needs ‖G_tr‖ ≤ M·(…);
- the validated-integrator error of the SDC stepper itself: error ≤ M·T·(defect).
All three need **M := sup_{0≤s≤t≤T} ‖U(t,s)‖** (Lemma P's open constant, 681–683). The energy identity gives
M ≤ exp(∫ sup S_eff) = e^{1.05·16.4} ≈ 3e7 (530). That is fine against residuals of 1e-12, but **fatal against
SDC defects of 1e-6–1e-5.**

## 4. Two ways to sharpen M (next)
(a) **Bootstrap from the numerics.** With Ũ the stepper's propagator and per-step relative defect η:
    m ≤ m̃ + N_s η m m̃ ⇒ **M ≤ m̃/(1 − N_s η m̃)**, where m̃ = sup over a start grid {t_k} of ‖Ũ(T,t_k)‖, the gaps between
    grid points are covered by e^{1.05 Δt}, and N_s = 164 steps. With m̃ ~ 10–100 this needs η ≲ 1e-4, a plausible
    SDC-4 level. Cost: dense Ũ(T,t_k) for K start times: K/2 extra column-periods, ×8 at K = 16. Expensive, but it
    reuses the same column driver.
(b) **Lyapunov weight (Lemma W).** Replace sup S_eff by a trajectory average: a periodic positive weight w with
    w_t + Ū·∇w + 2S_eff w ≤ λw, plus the commutator (pressure term ∫p u·∇w, which needs |∇ ln w| small, and the
    viscous ν∫Δw|u|²). λ is then the principal Floquet exponent of a scalar periodic transport problem, cheap to
    compute. If particles do not sit in the r ≈ 1.2 peak (S_eff = 1.05), λ ~ 0.3 gives M ~ e^{5} times sup w / inf w.
    That would make (a) unnecessary.
(b) is cheap and purely mathematical, so it comes first.
