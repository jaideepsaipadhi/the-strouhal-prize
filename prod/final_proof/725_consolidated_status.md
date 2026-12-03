# 725 — Consolidated status after 696–724: everything left converges on one dense forward + adjoint computation

## Closed or settled in this stretch
- **Y (orbit residual), crude route Y₀ ≤ bY:** ≈ 5.5e-5 < 6.6e-5 with the strip/exterior cut at x = 100 (724).
  The parts: disc 1.52e-5 (719, quadrature converged), closure gluing 2.6e-5 (Anderson closure loop, 718), W strip 48–100 9e-6 (723),
  far W residual ≲ 5e-6 (724). The closure loop itself works on this machine (GAL_PC_BLOCKTRI f32, 715).
- **Far residual of W:** harmless (induced velocity on r = 48 ≤ 1.5e-7). 660's slaved exterior holds with r_f ≈ 0.01–0.02.
- **Time integrator:** Radau IIA SDC removes stiff order reduction (707). Lemma S: ‖U − Ũ‖ ≤ 82·M_T·η (706). Bootstrap of M_T (704/706).
  Lemma W is dead (700). Weyl count (709).
- **Cost:** interface factorization (697), but no cheap certificate for Ψⁿ (711, wake production ≫ transport).

## What remains, all needing the dense machinery (forward runs + discrete adjoint)
| item | needs | from |
|---|---|---|
| b = ‖(I − Ψ)⁻¹‖ bordered | dense Ψ on the kept space | forward columns |
| M_T = sup_s‖U(T, s)‖ (Lemma S bootstrap) | adjoint (or K start times) | adjoint pass |
| **Z₂ (532 route C): Φ*, Γ, Γ*** | Φ* and Γ from forward columns; Γ* is the adjoint's dissipation form | forward + adjoint |
| Y₀ = ‖A F‖ (margin, replaces bY) | one extra column with F as data | forward |
| Z₁ tail terms (534) | ‖P_T M‖, ‖P_N M P_T‖ at κ_c ≈ 3.5 | forward columns + energy tail lemma |
Z₂ = 47 is an estimate, not a bound: 532's route C needs Γ, Γ*, Φ* as top eigenvalues of quadratic forms on the period. The rigorous versions
come from the same dense data.

## Correction to the cost estimates of 694–708
534 sizes the kept space for Z₁ at κ_c ≈ 3.5 (uniform), dim P_N ≈ 3e4 dofs, not 530/694's 1.2e4. So the dense column count is ~3e4, not 5.9e3
(R3). Revised: ~3e4 columns × (forward ~104 s Radau + adjoint ~104 s + strip flush 9 s) ≈ **1.8e3 CPU-h**. That is **~14 h on a 128-core node**;
it is not feasible on this machine. (The interface factorization and per-column cost from 697/707 are unchanged.)

## Remaining write-up-level constants (exterior, 636–646)
transit lemma (636), commutators (645–646), production transfer, Schur lift with interval quadrature, the far solve B⁻¹R_f a posteriori (724).
These are bounded computations on the far box, cheap here.

## Recommendation
The proof's remaining risk is concentrated in one large, embarrassingly parallel computation: dense forward + adjoint on ~3e4 columns. The code path is
known (libdisc + Radau SDC + interface factorization + C strip), except the discrete adjoint, which is not written.
Next on this machine: (1) the discrete adjoint of the Radau SDC disc step (needed regardless), validated by ⟨Sx, y⟩ = ⟨x, S*y⟩;
(2) the exterior constants list, which needs no dense compute.
