# 680 — Crushing the near-body certificate mathematically: what works, what does not

## A. Harmonic coupling is effectively nearest-neighbour (measured, inner disc)
‖A_q‖ (max coefficient, 678 core): q = 1: 4.1e5, q = 2: 1.1e3, q = 3: 15. The base street's harmonics enter the
linearization geometrically damped, ~370× per step from q = 1 to 2, ~70× from 2 to 3.
⇒ Split J = J_tri + J_rest, J_tri block-tridiagonal in k (q = 0, ±1), J_rest (|q| ≥ 2) a perturbation.
‖J_tri⁻¹J_rest‖ ≲ ‖J_tri⁻¹‖·‖A_2‖-scale. The ratio ‖A_2‖/‖A_1‖ ≈ 3e-3 is small enough to be a Neumann term if
‖J_tri⁻¹‖ is moderate. That is to be checked in physical norms.

## B. Block-tridiagonal certificate cost (no dense monodromy needed)
For J_tri, H = J_tri*J_tri − s²I is block-pentadiagonal in k. Block LDL with dense n×n pivots (n = per-harmonic
dimension): cost ≈ (2K+1)·4·n³/3 flops, memory ≈ 3n² complex.
| n | cost (K = 10) | memory |
|---|---|---|
| 3.6e3 (disc r ≤ 12) | 1.4e12 (~5 min) | 0.6 GB |
| 6e3 (disc + coarse strip to 60) | 7e12 (~20 min) | 1.7 GB |
| 3e4 (disc + strip at h = 0.25) | 9e14 | 43 GB ✗ |
The inertia count is exact (Sylvester), the shift is dimension-bounded as in 625, and the time tail |k| > K is a
resolvent bound. **For n ≲ 6e3 this replaces the 6 h dense monodromy by ~20 min.**

## C. Converting the harmonic-balance bound to the period-map b
𝔏 = ∂ₜ + A(t) on L²_per(0,T; X). Its inverse kernel is G(t,s) = Ψ_{s→t}(I − Ψ_s)⁻¹ (Ψ_s the monodromy started at s).
Then Ψ(I − Ψ)⁻¹ = G(T, 0⁺). A point evaluation of the kernel is controlled by ‖𝔏⁻¹‖ through parabolic smoothing in t
on a short window [0, ε] (G(T, 0) = G(T, ε)Ψ_{0→ε}, and the time average over [0, ε] of G(T, ·) is an L²_t object).
So ‖(I − Ψ)⁻¹‖ ≤ 1 + C(ε)‖𝔏⁻¹‖ with C(ε) ~ ε^{−1/2}·sup_{τ ≤ ε}‖Ψ_{0→τ}‖.
**Status: the identity is standard. The explicit C(ε) still has to be written out.** Alternatively, run NK in the HB
form for the LINEAR part only and keep the period map only for Y₀, which is what the proof already measures.

## D. The obstruction that remains: domain size, not harmonics
679: the disc alone (r ≤ 12) is closure-sensitive: no phase mode, a rotated near-marginal pair. A one-way cut is valid
only at x ≳ 100 (657/662). The near wake 12 < x < 60–100 must be inside the certificate. That needs n ≳ 2–3e4 at
the resolution the wake shear layers need (h ≈ 0.25 in y), which is out of reach for dense block pivots here (43 GB).
Two mathematical ways to cut n:
1. **One-way (parabolized) near wake.** For x ≳ 12 the wake is supercritical-convective: upstream influence is only
   elliptic Biot–Savart/pressure. Represent the strip by x-marching (block-bidiagonal in x columns of width
   ~50 unknowns) and eliminate it EXACTLY into an exterior DtN on r = 12, per harmonic pair. The cost is a sequence of
   small dense solves (columns), not a 2e4 dense pivot. The neglected upstream ellipticity is bounded as in 657, but
   now with an x-step instead of a cut.
2. **Envelope (phase-factored) strip**, as in the far field (630/638): the near-wake k-harmonics are carried waves
   with known phase speed. Factor e^{iκx} and resolve only the envelope at dx ≈ 1–2 instead of 0.25:
   n_strip drops ~4–8×, total n ≈ 6–8e3. That is in range of B.
Route 2 is the same trick that made the far field cheap. Next: build the phase-factored near-wake strip coupled to the
r ≤ 12 disc, and certify J_tri on it by block LDL.
