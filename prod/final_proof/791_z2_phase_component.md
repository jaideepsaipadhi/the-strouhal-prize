# 791 — The phase component of Z₂ is ≈ 10× the bulk term along the phase direction itself, O(1) elsewhere

Computation (`scripts/a412/z2phase.py`, same machinery as 790). For a unit direction x (extended state,
normalised on Y), run the linear period from (Y₀, c) to get the step states x(t_n). The quadratic source is
q = −(u_x·∇ω_x), evaluated at mid-step on the quadrature radii × 256 angles, using libdisc's 4th basis block for
ω_r and FFT in θ, then projected to m < 64. It is paired with the adjoint bars λ of E's left phase vector, as in
790. Reported (coefficient norms, as in 790): the unpropagated size ‖Σ H M⁻¹⟨q, φ⟩‖ = "‖D²‖", and the split-norm
term |w·D²|/γ.

| direction x | ‖D²[x, x]‖ | ‖w·D²[x, x]‖/γ | ratio |
|---|---|---|---|
| phase mode v_E | 4.81 | 45.9 | **9.5** |
| 1.676 mode | 0.074 | 0.143 | 1.9 |
| random (white coefficients) | 2.1e4 | 455 | 0.02 |

Reading.
- Along the phase direction itself, the second variation has a large phase component: perturbing along ẏ by ε
  shifts the period at order ε². This is the amplitude–frequency coupling of the limit cycle, a physical effect,
  not an artefact. In 785's split norm it makes Z₂ effectively ≈ 10× its bulk value in that direction.
- For the other directions tested the phase term is at most 2× (1.676 mode), or negligible (rough random data,
  whose bulk term is dominated by high-m self-advection).
- So the price of the phase mode's non-normality is now located precisely: **none in Y (790), ≈ 10× in Z₂, only
  for perturbations along the phase direction.** Because the bordering removes the phase direction from the
  correction space up to O(γ) (the Ω-column absorbs it), the relevant Z₂ is sup over x in the phase-conditioned
  space. Its phase-direction content is then bounded by the 1.676-mode/random levels (≤ 2), unless the phase
  condition is the Y-part ẏ condition, which leaves O(1) phase content in x.

Consequence. With ℓ = w_E (787/788's recommendation) the corrections satisfy w_E·x = 0, which suppresses x's
component along v_E only up to γ. The 9.5× case is therefore genuinely in play. Budget it as Z₂_R ≤ 10·Z₂ until a
sup over the constrained space is measured (a small Lanczos on the bilinear form restricted to w_E^⊥).

## 791b — Wider sample (z2phase2.py): all of E's Floquet vectors and the deflated band, projected to w_E·x = 0
Directions with negligible disc content (‖D²‖ ≲ 1e-19: record-only modes, the Im(m=0) pair) are dropped. The
"1.000" frozen-row modes are inadmissible (754).

| direction (w-projected) | ‖D²‖ | ‖w·D²‖/γ | ratio |
|---|---|---|---|
| 0.524 ± 1.592i | 0.074 | 0.14 | 1.9 |
| −0.738 ± 0.625i | 0.97 | 2.5 | 2.6 |
| 0.176 ± 0.866i | 0.69 | 1.4 | 2.0 |
| 0.584 ± 0.569i | 5.66 | 23.3 | 4.1 |
| 0.792 ± 0.099i | 3.05 | **74.4** | 24 |
| band 0.787 | 1.01 | 2.2 | 2.1 |
| band 0.777 | 0.19 | 7.2 | 37 |
| band 0.773 | 0.75 | 3.7 | 4.9 |
| band 0.721 | 1.35 | 14.4 | 10.7 |
| band 0.609 / 0.585 / 0.571 | 0.41 / 0.67 / 0.89 | 0.77 / 6.6 / 3.2 | 1.9 / 9.8 / 3.6 |
| phase v_E (unprojected, 791) | 4.81 | 45.9 | 9.5 |

The per-direction ratio is not the relevant number. Z₂ is a supremum, so compare the largest phase term with the
largest bulk term over the sample. Max ‖w·D²‖/γ = 74 (the 0.792 pair), against max ‖D²‖ = 5.7 (the 0.584 pair).
**Z₂ in the split norm ≈ 13 × the bulk Z₂** on this sample. The w-projection does not remove the effect: the
0.792 pair (slow, oscillatory, near-body) carries a large phase component at second order.

Budget revision: Z₂_R ≲ 15·Z₂ (sample sup 13, plus margin) until a true constrained sup (Lanczos on the
second-order form, needing a second-order adjoint) is available. Against the earlier ×10 placeholder, this is
the honest figure.
