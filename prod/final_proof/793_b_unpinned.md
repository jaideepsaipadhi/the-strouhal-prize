# 793 — b is the deciding number and is not yet pinned for the operator now in use

What b means now. NK posed at the E level (788) with the phase-split norm (785): b = ‖A‖ for A ≈ the bordered
inverse of I − E, in 750's NK norm. Splitting off the phase direction, b ≤ ‖P‖ + ‖v‖_D + (Ω part), with
P = (I − QEQ)⁻¹ on the phase-conditioned complement.

What is known:
- Lower bounds by test vectors (`blow.py`, `bneu.py`): ‖x‖/‖(I − M)x‖ ≤ 1.34 for band vectors and a random vector;
  Neumann partial sums on a random x converge to 1.04 by k = 5. Uninformative, because random NK-norm
  vectors sit in fast-decaying high modes.
- Upper bound from the transient (752: ‖(QE)^k‖_D ≥ 246, 340, 91 at k = 2, 4, 8, decaying ≈ 0.72/period beyond):
  Σ_k ‖(QE)^k‖ is in the low thousands. That is a valid but very crude bound, since the dominant amplified
  directions are oscillatory (the 0.584, −0.738, 0.792 pairs) and partial sums cancel.
- The b ≈ 10.5 used in 792 is an earlier estimate (6xx–73x) for a different setting: Schur/disc-level with the
  exterior frozen into the disc norm. It is not a measurement of P.

So b is somewhere between ~1 and ~3e3 for the operator actually in use. The budget of 792b (closes at b ≈ 10.5,
fails at 15) cannot be read until b is measured.

How to pin it (cost on this 2-core machine, after 787):
- A Hager–Higham style estimator, i.e. power iteration on A^*A with A applied by deflated-Neumann solves (≈ 40
  matvecs each, ≈ 30 min forward, ≈ 60 min adjoint): 4–6 iterations ≈ 6–9 h, giving a reliable lower bound that
  is usually within 2× of ‖A‖.
- At the Schur level (783 equivalence) the same with Ψ' would cost more per apply (≈ 5 min at 1e-6) but act on Y
  only.

Recommendation: run the E-level estimator in the background (≈ 8 h), seeded from the 0.792/0.584/−0.738 pair
vectors, which carry the transient. Until then the honest status is "phase cost located and modest (×2.4 in Z₂,
none in Y); b open".
