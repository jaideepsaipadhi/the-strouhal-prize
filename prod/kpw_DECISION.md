# kpw_DECISION — k=0 psi weight: (a) weaker weight on psi_0, or (b) wake-deficit border mode? (item k0-psi-weight-decision, prefix kpw)
Math only. The only computation was one 2 s scipy quadrature, which evaluated the two integrals in §2 (float values, not interval-certified). No MORNING_RUNS entry was added: no small run closes this gap.
Labels: [P] proved; [P*] proved up to a float quadrature; [E] estimate; [M] missing.
Inputs: k0g_GRAD §4 (sqrt R in the psi_0 row via the dipole m1), lipx_Z2 (§1 norm, §2 bilinear, §6 rows), NIGHT_LOG psi-row-norm (Q is bordered by the momentum balance Q - D - Phi_nl(R) = 0).

## 0. Decision
**Choose (b): split off an explicit wake-deficit border mode, and identify its amplitude with the existing Q/momentum border. Also add the force functional ell to Y.**
**(a) is rejected.** Reweighting cannot change the size of the product Z2 = ||A||·Lip. It only moves the sqrt R from ||A|| into Lip (§3, [P]).
Honest caveat: (b) removes the sqrt R from ||A||, and the growth is then located in exactly one scalar, Lip_ell (§4). Lip_ell is bounded crudely by 2·I2 = 145 [P*]. It is O(1) only under a wake-structure estimate [E]. So (b) is not a free lunch. It isolates the growth into one explicit integral that can be sharpened; it does not remove it.

## 1. Source of the growth [P]
- On Fix(S), the k=0 components are odd in y (psi_0, omega_0, g_0), so the mass ∫g = 0 and the lift ∫y1 g = 0.
- The force functional **ell(g) := ∫_D y2 g** is even, so it does not vanish.
  - For vorticity data g = curl f it equals -∫f1 plus a wall term, i.e. the net drag-direction force of the data.
- The far field of the k=0 inverse is ell(g) times the Oseenlet deficit (k0g §4). In W|grad psi| the Oseenlet has an O(1) norm, but the coefficient satisfies
  |ell(g)| <= L_R ||g||_{W^3},  with L_R := ∫_D |y2| W^{-3}.
- L_R ~ c sqrt R comes from the wake strip |y| < sqrt(2x), where ∫ x·x^{-3/2} dx ~ sqrt R. A log R part comes from off the wake.
  - The bound is sharp: take g = sign(y2) W^{-3} on the wake strip.
  - So the growth is genuine for the pair (X, Y = W^3 sup) [P].

## 2. Numbers [P*]
- L_R(100) = ∫_D |y2| W^{-3} = **54.2**.
- I2(R) := ∫_D W^{-2} = ∫_1^R 2 pi r / ((1+r) sqrt(1+2r)) dr. This is exact in angle, using ∫dθ/(a - b cosθ) = 2pi/sqrt(a^2 - b^2).
  - I2(100) = **72.5**; I2(1e4) = 871. Asymptotically I2 ~ pi sqrt(2R).

## 3. Why (a) fails [P]
- Put the weight mu on the psi_0 component: n_0 = max(mu sup W|grad psi_0|, ...).
- The psi_0 rows of A scale as mu·a_psi sqrt R. The other rows are unchanged (value a_oth).
- In D^2F[h,g] the term u_0^h·grad omega^g_l has W^3|.| <= mu^{-1} n_0(h) n_l(g). So the k=0 column of Lip scales as 2/mu.
- Then ||A||·Lip = max(mu a_psi sqrt R, a_oth) · max(2, 2/mu) >= 2 a_psi sqrt R for every mu, with equality at mu = 1 when a_oth <= a_psi sqrt R.
- So (a) never lowers the product bound. It is at best cosmetic, and it hurts when mu < 1 makes 2/mu dominate. (a) also does not touch Y0.
- A true gain would need Z2 computed jointly as ||A D^2F|| rather than as a product. That joint quantity is exactly the scalar of §4, so any honest version of (a) collapses into (b).

## 4. Variant (b), stated precisely
**Spaces.**
- X_0 := R·Psi_D ⊕ X~_0, where Psi_D is the explicit Oseen deficit mode: the k=0 response to a unit force, truncated on D and matched to the DtN rows at r=R.
- X~_0 = {psi_0 in X_0 : ell(-Delta psi_0-type data) = 0}, i.e. the dipole-free part.
- Norm: |c|·||Psi_D||_X + n_0(psi~_0). The amplitude c is exactly the deficit flux Q already bordered in NIGHT_LOG (psi-row-norm), so **no new unknown is needed. Q gets a basis function instead of a jump condition.** [P, structural]
- Y+ := Y ⊕ R, where the extra component is |ell(g_0)|, carried at weight 1.

**Inverse.** A g = ell(g)·Psi_D + A_⊥ g. Here A_⊥ has zero dipole, so its psi row loses the m1 term of k0g §4.
- ||A||_{Y+ -> X} <= max(||Psi_D||_X, ||A_⊥||) [P, structure].
- ||A_⊥|| has no sqrt R from m1 [E]. The remaining k0g far-field constant is the [E] log R ~ 20-50, and the rigorous crude value is 2.5e4 [P*].

**Lip_ell (the new scalar).**
- ell(u·grad omega') = ∫ y2 div(u omega') = -∫_D u2 omega' + ∮_{r=R} y2 (u·n) omega'. The wall term vanishes because u = 0 on the cylinder.
- For k=0×k=0: |∫ u2 omega'| <= (W|u|)(W|omega'|) I2 <= I2 n n'. Symmetrising gives Lip_ell <= 2·I2 = **145 at R=100** [P*, volume part].
- The r=R boundary term: |∮| <= 2pi R^2 · W_max^{-2} n n' ~ 2pi·(R/2) n n'. It is **[M]**. It must be merged with the DtN rows, and it is of the same kind as the FFA_LEMMA_A outer-layer caveat (1).
- For j != 0 or l != 0 the weight is W^{-4} (a_k = 3), which gives a finite constant ∫W^{-4} [P, R-uniform].
- Sharp version [E]: in the true wake, u2 ~ x^{-1} and omega_0 ~ x^{-1}, so ∫u2 omega' converges. That sharp value is only reachable if X carries W^2|u2_0| or W^2|omega_0| in the wake. Generic W^3 data do not give this (k0g §3: omega_0 is only W^1). **So O(1) Lip_ell is [E], and it is conditional on a wake-anisotropic weight [M].**

**Y0.** ell(F(x_bar)) is the orbit's momentum defect, i.e. the residual of the Q-border row. It is small whenever that row is solved, and it enters Y0 at weight 1 [P, structural; number M].

## 5. Consequences for lipx_Z2 §6 and for Z2
- **§6 row families.** The G_psi row at k=0 is now applied to A_⊥ only, plus one explicit function Psi_D. The norm of Psi_D is a closed-form Oseenlet quantity that can be evaluated once. Add a **third row family: the ell-row** (one scalar per orbit; it is a linear functional of the finite-block output, so it costs O(nnz) with the same comparison-matrix machinery) [P structure].
- **§1 norm.** Replace n_0 by the split norm of §4, and add |ell(g_0)| to Y. The two-sided convention of lipx §4 is unchanged, since ell lives only at k=0.
- **§2 bilinear.** Lip_int = 2 (C_h = C_BS = C_grad = 1) still holds for the Y-part. The Y+ extension adds exactly Lip_ell.
- **Revised formula:**
  Z2 <= ||A_⊥ ⊕ Psi_D||_{Y+->X} · [ 2 + L_Lambda + L_ext + L_mix + Lip_ell ].
  - Crude: Lip_ell <= 145 [P*, plus the boundary term M], which replaces the sqrt R in ||A||.
  - Target: Lip_ell = O(1) [E, needs the wake weight].
- **Effect on the radii-polynomial feasibility.** With the crude 145, Lip is about 150, so Z2 is about 150·||A||. That is about 30 times the indicative lipx value (Lip about 5). The Y0 requirement tightens from 1.7e-4 to about 6e-6 (indicative, [E]).
  - Under (a) or no action, the same factor is present but hidden inside ||A|| (a_psi sqrt R, with a_psi from the 1e5 conditional bound, which is far worse).
  - (b) therefore strictly improves the bookkeeping and puts the obstruction in one integral.

## 6. Remains
1. [M] The wake-anisotropic weight (W^2 on u2_0 / omega_0 inside the wake strip) that makes Lip_ell R-uniform. This is the same KNP-type lemma as k0g §7.1.
2. [M] The r=R boundary part of Lip_ell, to be merged with the DtN/tau_R rows and the FFA outer layer.
3. [M] The explicit Psi_D (Oseenlet truncated on D, matched to DtN) and ||Psi_D||_X. This is closed form; one could later propose a tiny quadrature for it, but that is not done here.
4. [E] ||A_⊥|| without the sqrt R. This follows from k0g §4 once m1 = 0; it is not re-proved.
