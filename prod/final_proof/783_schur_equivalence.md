# 783 — Correction to 782: I − E and I − Ψ' are Schur-equivalent, so the E-based NK prices the right operator

Write the extended state as (Y, c), with c the carried records. E is linear:
  E = [[E_YY, E_Yc], [E_cY, E_cc]].
psi_fwd (cpladj l.164) iterates c ← E_cY Y₀ + E_cc c with Y₀ held, and returns y = E_YY Y₀ + E_Yc c*. So, exactly,

  Ψ' = E_YY + E_Yc (I − E_cc)⁻¹ E_cY,

and Ψ' is the Schur complement:

  I − E = [[I − E_YY, −E_Yc], [−E_cY, I − E_cc]],   (I − E)/(I − E_cc) = I − Ψ'.

Hence, whenever I − E_cc is invertible (psi_fwd converges, so ρ(E_cc) < 1):
- the periodic orbits of the extended map are exactly the fixed points of the Schur map, (I − E)(Y, c) = 0 ⟺
  (I − Ψ')Y = 0 with c = (I − E_cc)⁻¹E_cY·Y;
- I − E is invertible iff I − Ψ' is, and the two inverses are explicit block formulas of each other, with
  ‖(I − E)⁻¹‖ bounded by ‖(I − Ψ')⁻¹‖ and ‖(I − E_cc)⁻¹‖ times the off-diagonal blocks.

So for Newton–Kantorovich the two formulations are equivalent. Contrary to 782, the extended-state programme of
745–753 does price an operator equivalent to the one the proof needs. What E's eigenvalues are *not* is the flow's
Floquet multipliers: the 1.68 pair and the 0.957 phase eigenvalue belong to the lagged sweep. For the NK this only
matters through the solver, where Neumann on E must deflate that pair (as 748–753 already deflate the slow set), and
through conditioning, which is identical by the Schur formula. 782's other conclusion stands: at the fixed point the
lagged closure with CN forcing is the most accurate of the closures tried (3.6 % phase defect against 7–21 %).

What the phase-mode defect means for NK. (I − Ψ')ẏ has relative size ≈ 3.6 % (vorticity) instead of 0, because the
coupled model's exterior/m=0 closure is a few per cent from the flow's. In the bordered system ([Ω, phase] unknowns,
756–757) this sets the conditioning in the phase direction: the smallest singular value of I − Ψ' is O(3.6e-2)
rather than O(1e-3), and the bordering removes it. It is not a contradiction with Y. Y measures how well the
*orbit* solves the model (5.5e-5). The 3.6 % measures how well the *model's linearization* reproduces the flow's
symmetry, which is a modelling-accuracy statement relevant only if the proof claims the model is the flow. The
model-to-flow defect enters as its own certified term (the exterior/closure constants of 739–744).

Consequences:
1. 748–753 stand: radius 0.609 after deflating 20 modes, transient ≲ 340, ≈ 60–120 CPU-h. 754's frozen-row
   restriction is still required.
2. The bordering must use Ω and the phase condition on the *Schur* level (Y only), as 154/530 specify, with the
   E-level bordering columns obtained by the block formula.
3. 767–779's closures are alternative models, not fixes. The production closure stays lagged + CN.
