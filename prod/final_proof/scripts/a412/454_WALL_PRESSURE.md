# 454 — the wall part of the annulus pressure

Pressure split p = p_int + p_w: p_int carries Lap p = -2 d_j(v_i d_i U_j) (bounded in 453 by 2|v.grad U|); p_w is
harmonic with the no-slip Neumann data d_n p_w = nu Lap v . n = nu d_tau omega on r = 1 (2D, div-free: Lap v = -grad^perp omega).
Mode by mode: p_w,m = c_m r^{-|m|} e^{i m th}, |c_m| = nu |omega_m(1)|, m = 0 absent (d_tau).  On the annulus r >= 2:
   |p_w|_A^2 = 2 pi nu^2 sum_m |omega_m(1)|^2 int_2^6 r^{1-2|m|} dr,   int = ln 3 (m = +-1), <= 2^{2-2|m|}/(2|m|-2) (|m| >= 2)
=> geometric in |m| (2^{-|m|}); only the lowest angular modes of the wall vorticity matter.
Obstacle: the wall-vorticity trace is NOT controlled by the instantaneous energy dissipation (needs grad^2 v).
Resolution: estimate over the PERIOD, not instantaneously: parabolic smoothing gives int_0^T t |grad^2 v|^2 dt
<= C_sm |v(0)|^2 for L2 data, so int_0^T |omega_m(1,t)| dt <= C_tr sqrt(T) ... (t^{-1/4}-integrable), and
   int_0^T |J_w| dt <= 2 |chi'| nu sqrt(2 pi ln 3) C_tr' T^{1/2} |v(0)|^2  ~ 0.04 * 0.25 * 5.2 * 4 * C_tr' ~ 0.2 C_tr'.
=> the wall pressure is an ADDITIVE O(nu) correction to the Q-block contraction (e^{-delta T} -> e^{-delta T} + c_w), not a
   mode-count increase; it does not change the ~830 estimate, provided C_tr' (smoothing x trace constant for the
   linearised operator on Z1 over one period) is O(1).  C_tr' itself: explicit Stokes-semigroup smoothing on the disc
   exterior with the strain perturbation (Gronwall over one period with rate <= sup s = 3.26 near the wall is too lossy:
   e^{3.26 T} ~ e^{53}) -> it must be taken on the Q-part only (rate <= -delta) — consistent, but to be written out.
