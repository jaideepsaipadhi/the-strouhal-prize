# 794 — Power estimate of b = ‖(I−M)⁻¹‖ in the NK norm (unbordered): the phase mode owns it

Setup: M = D·Q E·D⁻¹ (doc 750 norm, β=0.1, S=0.05, S_GK=2.6e-4), Neumann solves forward/adjoint (best.py).

Results
- it 0 (seed: 0.792/0.584/−0.738 pair vectors): ‖(I−M)⁻¹x‖ = 1.02, power est 4.56.
- it 1 (x = normalised adjoint output): ‖(I−M)⁻¹x‖ ≥ **3472** (Neumann truncated at k≈10; true value larger).

Diagnosis (bchk2.py): x has a component a·v along the phase mode (μ=0.9574) of size |a|‖Dv‖ = 255,
with left/right 1/cos γ = **1806** in the NK norm. Predicted share |a|‖Dv‖/|1−μ| = 5977, which
accounts for all of it (the 0.964/0.942 modes contribute 0). Nothing else in the spectrum is involved.

So the unbordered b is ~1/((1−0.957)·cos γ) ≈ 4e4 — exactly the 1/γ cost that the bordering /
split norm (doc 785) is designed to remove. This is a confirmation, not a new obstruction:
the unbordered operator can never close the budget (needs b ≲ 10.5).

Next (running): the same estimator on the spectral complement of the phase mode
(PROJ=1, P = I − v wᵀ/(wᵀv)), which is the operator bordering actually inverts.
Budget closes if that b ≲ 10.5 (2·Y₀·b·Z₂ < (1−Z₁)², Y₀=4e-5, Z₂=118 phase-inclusive, Z₁=0.47).

## Addendum: spectral-complement run (PROJ=1)
- it 0: forward 6.31 (fresh x = P(it-0 adjoint output)), adjoint Neumann grows to |y| ≈ 9.2e3 by k=5.
- Earlier un-renormalised attempt: forward 7.4e3 at k=5.
Interpretation: the oblique projector P = I − v wᵀ/(wᵀv) has ‖P‖ = 1/cos γ = 1806, so any error in the
computed eigenpair (v, w) leaks back into the phase direction amplified by ~1806/|1−μ| ≈ 4e4. The
complement measurement is numerically ill-posed at this cos γ; it cannot certify b. Killed.

Conclusion: b must be measured on the **bordered** operator itself ([I−QE, c_Ω; ℓᵀ, 0] with the doc-785
split norm), which is well conditioned by construction — not via an oblique projector. That needs the
E-level c_Ω column (pending task). Until then b for the budget is unpinned; the unbordered value (≈4e4)
is confirmed fatal and the only route is bordering.
