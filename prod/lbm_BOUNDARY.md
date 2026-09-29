# lbm_BOUNDARY: the r=R boundary term of Lip_ell (kpw_DECISION §4)
Item lipell-boundary-merge (prefix lbm). Math only. No .py files were modified. One quad check of a closed form, a few seconds. No MORNING_RUNS entry.
Tags: [P] proved, [E] estimate, [M] missing/design.
Conventions: nu = 2/Re, D = {1<r<R}, W = sqrt(1+r) sqrt(1+s), s = r - x1 (ASM_THEOREM §0). Sector k=0 on Fix(S). L w := nu Lap w - d1 w, L* v := nu Lap v + d1 v (xrow §0, lam_e = 0).
Term: T(u,w') := ∮_{r=R} y2 (u·n) w' ds, with the kpw §4 pointwise inputs |u| <= n/W and |w'| <= n'/W.

## 1. The crude bound was too crude: T is only log R, even before any merging [P]
- On r=R: W^{-2} = 1/((1+R)(1+R-R cos th)), |y2| = R|sin th|, ds = R dth.
- Exact: ∫_0^{2pi} |sin th| dth/(a - b cos th) = (2/b) ln((a+b)/(a-b)), with a=1+R, b=R (substitute t = cos th on each half).
- Hence |T| <= n n' · ∮|y2| W^{-2} ds = n n' · **B(R) := 2R ln(1+2R)/(1+R)**.  [P]
- B(50) = 9.05, **B(100) = 10.50**, B(200) = 11.93, B(1e4) = 19.8; B(R) ~ 2 ln(2R). Checked against scipy quad to 1e-14. [P, verified]
- Symmetrised (u from h, w' from g, and vice versa): Lip_ell,bdry <= 2B(R) = **21.0 at R=100**.
- Reason kpw got ~pi R: it used sup_{r=R} W^{-2} = 1/(1+R) around the whole circle. W^{-2} is that large only on the downstream wake arc |th| <~ R^{-1/2}, where |y2| is small; upstream W^{-2} ~ 1/(2R^2).
- So even with no structural change, Lip_ell <= 2 I2 + 2B = 145 + 21 = **166 at R=100** [P*: I2 from kpw §2]. The growth is log R in the boundary part, not R.

## 2. Where T lives: it is the nonlinear part of the exterior deficit amplitude [P]
Step 2.1 (exterior Oseen representation, k=0) [P].
- h = y2 is harmonic and d1 y2 = 0, so L* y2 = 0.
- Green's identity (xrow §1) on {r>R} with v=y2, w=omega^ext, L omega^ext = 0, outward normal n = -e_r at r=R:
    0 = -∮_{r=R} [nu (y2 d_r w - w sin th) - cos th · y2 w] ds + Phi_inf,
  where Phi_inf = lim ∮_{r=rho} [...] is the wake momentum flux, i.e. the Oseenlet deficit coefficient (the psi-row border D / Q).
- Hence Q_ext = ∮_{r=R} [ y2 q_lin - nu w sin th ] ds,  q_lin := nu d_r w - cos th · w  (the xrow flux). (2.1)
Step 2.2 (interior) [P].
- In D the k=0 vorticity equation is L w = N + f with N = div(u w') (the bilinear part). Green on D with v=y2; the wall r=1 gives the wall-force term F_wall (u = 0 there, so no nonlinear wall term).
    ∮_{r=R} [ y2 q_lin^- - nu w sin th ] ds = F_wall + ∫_D y2 (N + f).   (2.2)
- ∫_D y2 div(u w') = -∫_D u2 w' + T(u,w').   (2.3)
Step 2.3 (gluing) [P].
- The exact DtN (xrow (O) with S_0) imposes continuity of w and of q_lin across r=R. Then (2.1) = (2.2), so
    Q_ext = F_wall + ∫_D y2 f - ∫_D u2 w' + T(u,w').
- So T is exactly the nonlinear momentum flux u_r w' through r=R, which the linear-flux interface transmits into the deficit amplitude. It cannot "cancel" inside the current rows: with linear-flux continuity it is a genuine part of ell. [P, negative]

## 3. Merge: conservative (total-flux) interface [P algebra, M design]
- Change the omega-DtN row from continuity of q_lin to continuity of the TOTAL advective-diffusive flux:
    S_0 q = (K_0 - I/2) w,   q := nu d_r w^- - cos th · w^- - b,   b := (u·n) w'|_{r=R}  (bilinear part only; the base-flow part of u·n is kept exactly as in the row now).   (3.1)
- Then the exterior sees q_ext = q_lin^- - b, and (2.1)-(2.3) give
    Q_ext = F_wall + ∫_D y2 f - ∫_D u2 w'.   (3.2)
  **The boundary term T cancels identically** [P]. The Y+ functional becomes ell_tot(g, b) := ∫_D y2 g - ∮_{r=R} y2 b, and
    Lip_ell = volume part only <= 2 I2 = 145 at R=100 [P*], R-growth ~ pi sqrt(2R) from I2, not from the boundary.
- What moved: b becomes a new Y component (a boundary row datum at r=R). [P structure]
  - Pointwise: |b| <= n n' W^{-2}|_{r=R} <= n n'/(1+R), and sup_th W^2|b| <= n n' (weight W^2 on the circle). Lip_b = 2 in that norm (both orderings). [P]
  - Its dipole part is already counted in ell_tot, so A acts on b only through the dipole-free layer response A_⊥^bdry. [P structure]
  - ||A_⊥^bdry|| (X-norm of the Oseen response to a zero-y2-moment single layer on r=R with density W^{-2}) is **[M]**. Heuristic [E]: a zero-moment layer of total mass ∮W^{-2}ds ~ B(R)/R·O(1) = O(ln R/ sqrt R) produces an Oseen quadrupole-type far field with no sqrt R; expect O(1).
- Is (3.1) legitimate? [M design]. It changes the truncated problem only by the nonlinear term u_r w' at r=R, which is the physically correct interface (the true flow conserves total vorticity flux); both interfaces are O(tail) modellings of full NS outside R. The FFA_LEMMA_A tail/caveat (1) (assumed Oseen decay of v1) must then be restated for this closure; the orbit must be re-solved with (3.1) (a change to omann.py rows, not done here, not proposed to run).

## 4. Recommendation
- Option I (no code change): keep the linear interface and use §1: Lip_ell <= 2 I2 + 2B(R) = 145 + 21.0 = 166 at R=100 [P*]. The boundary part grows as 4 ln(2R), not pi R. This alone closes remains item 2 of kpw §6 as a bound.
- Option II (merge, §3): T cancels exactly; Lip_ell <= 2 I2 = 145, at the price of one new boundary Y-component b with Lip_b = 2 and the [M] constant ||A_⊥^bdry||.
- Given B(100) = 10.5 is only 7% of 2 I2, Option I is cheaper and sufficient; Option II only matters if the volume part is later made O(1) by the wake weight (kpw §6 item 1), since then 2B ~ 21 would dominate.

## 5. Status
- [P] closed form B(R), Lip_ell,bdry <= 2B(R); verified numerically.
- [P] identification of T as the nonlinear momentum flux in Q_ext; exact cancellation under the total-flux interface.
- [P*] 145 inherits kpw's I2 (the pointwise inputs |u|,|w'| <= n/W are kpw's; for j,l != 0 the weight is W^{-4} and the boundary term is O(R^{-1}ln R), R-uniform).
- [M] ||A_⊥^bdry||; legitimacy and re-solve of the (3.1) closure; FFA caveat (1) restated for it.
