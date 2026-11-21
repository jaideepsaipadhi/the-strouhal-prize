# 450 — wall gluing: what the architecture must be, and one new obstruction

New obstruction (found while gluing): in |w|_eta = int e^{-2 eta x}|w|^2 the space admits vorticity GROWING like
e^{eta x} downstream; its Biot-Savart velocity diverges, so the near-wall velocity block cannot be driven by it.
=> the weight must be CAPPED: phi = -eta min(x, X), X ~ R0 (100-200).  Beyond X there is no advective-weight damping and
the far wake has no uniform per-period contraction (OU decay e^{-T/(2x)} ~ e^{-0.04} at x = 200), but it is CAUSAL:
it receives from upstream and feeds back only through Biot-Savart (log-weak).  So the far wake is not put into M at all:
it is inverted in the time-periodic frame by the group-A far-wake inverse (Gamma ~ 1.7), and enters M only as a
bounded boundary operator at x = X.

Resulting three-zone architecture:
  Z1 wall layer 1 <= r <= r_w (r_w ~ 3): velocity form, v = 0 at the wall, energy + Hardy; in the slow block P.
  Z2 mid field r_w <= r, x <= X: vorticity form, capped weight e^{-eta min(x,X)}, damping eta U_x; Weyl/P count from
     the comparison operator; recirculation bubble inside P.
  Z3 far wake x > X: group-A OU inverse (time-periodic), causal coupling.
Glue terms to bound: (i) Z1/Z2 annulus: pressure <p, 2 chi grad chi . v> by a local elliptic (Cacciopoli) estimate on
the annulus in terms of the Z2 vorticity norm + Z1 energy; (ii) Biot-Savart from Z2 (capped weight => finite) and Z3
(algebraic, log-type) into Z1; (iii) Z2 -> Z3 trace at x = X (the group-A interface data, already specified in the
ledger: w, u', w_y, w_yy, w_x on |y| <= 22.6); (iv) Z3 -> Z2 feedback (Biot-Savart, small).

Numerical evidence that the slow block is small (447 model: r <= 40, sponge = stand-in for outflow, vorticity L2):
singular values of M drop below 1 after ~5 directions (s6 = 0.52, s11 = 0.25) — far below the energy-worst-case Weyl
count (110-600).  The rigorous P dimension will sit between these.
