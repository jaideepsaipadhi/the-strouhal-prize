# 451 — glue bound 1 (wall-layer annulus) and a first look at the mid-field coupling

Cutoff chi(r) = 1 (r <= a), 0 (r >= b), annulus A = [a, b] = [2, 6], sup|chi'| ~ 0.25.  E1 = 1/2 int chi^2 |v|^2.
d/dt E1 = -nu int chi^2 |grad v|^2 - int chi^2 v.S v + J_adv + J_visc + J_pres, with
  J_adv  = int chi chi' U_r |v|^2                       |J_adv|  <= sup|U_r| sup|chi'| |v|_A^2
  J_visc = -2 nu int chi chi' v . d_r v                 |J_visc| <= 2 nu sup|chi'| |v|_A |grad v|_A
  J_pres = 2 int chi chi' p v_r.  The mean of p drops EXACTLY: the flux int v_r r dtheta = 0 on every circle (div v = 0,
           no flux through the wall), so int (chi^2)'(r) v_r dA = 0.  Then
           |J_pres| <= 2 sup|chi'| C_P(A) |grad p|_A |v|_A,  C_P(A) ~ (b-a)/pi ~ 1.3 (annulus Poincare, mean-free),
           |grad p| <= |U.grad v + v.grad U|  (Helmholtz projection is an L2 contraction)  <= U_inf |grad v| + G_A |v|.
High-frequency (Q) part, |grad v_Q| >= xi |v_Q|: the glue acts like an extra potential + first-order term on A:
   nu xi^2 > (sup|chi'| C_P U_inf) xi + s(x) + sup|chi'| (C_P G_A + U_inf) + delta
   numbers (U_inf 1.19, G_A ~ 1.5 on [2,6], s <= 0.43): linear coeff 0.39, extra potential ~0.8
=> Weyl cost of the glue ~ area(A) (0.8 + 0.39^2/(4 nu)) / (4 pi nu) ~ 100 * 1.75 / 0.5 ~ 350 modes; plus strain on
   r <= 6 (~35) and delta-term (small).  Near-field slow block ~400.  ESTIMATES, not yet rigorous constants.

Mid field (Z2, vorticity, capped weight): the orbit-gradient term u(w).grad Om with |grad Om| ~ 0.2 in the wake (x ~ 20)
is 15x the advective-weight damping eta U_x ~ 0.014 (eta = 0.02) for LOW modes -> not absorbable there.  But
Biot-Savart gains a derivative: for high modes |u(w_Q)| <= |w_Q| / xi, so the condition is nu xi^3 > |grad Om|,
xi > (0.2/0.04)^{1/3} = 1.7.  Weyl count over the wake strip to X = 100 (area ~800): 800 * 2.9 / (4 pi) ~ 185 modes.
=> total slow block ~ 400 (near field) + ~200 (wake strip) ~ 600, of the same order as 448's worst case; the numerical
monodromy (447) says ~5-10 directions actually exceed 1.
Open: rigorous C_P, G_A, sup|grad Om| on Z2 from the orbit; low-mode wake-strip coupling is handled by putting those
~200 wake modes in P (computed), not by inequality.
