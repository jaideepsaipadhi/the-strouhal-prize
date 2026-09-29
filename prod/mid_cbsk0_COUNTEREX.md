# mid-cbs-k0: C_BS for k=0 on Fix(S) with MID_NORMS weight sup W|omega_0|  -- INFINITE [PROVED, counterexample]

Setting: D={r>=1}, W=sqrt(1+r)sqrt(1+r-x1). Question: is sup W|grad psi| <= C sup W|omega| for omega odd in theta
(Fix(S), k=0), Delta psi = -omega, psi|_{r=1}=0? Answer: NO. Not even grad psi in L^inf.

Counterexample. W^2=(1+r)(1+r-x1) <= (1+r)(1+2r) <= 2(1+r)^2, so W <= sqrt2 (1+r).
Take omega = c sin(theta)/(1+r), c = 1/sqrt2. Then:
- odd in theta (in Fix(S) for k=0), smooth on D, sup W|omega| <= 1;
- |grad omega| <= C r^-2, so also sup W^2|grad omega| < inf (the b_0 seminorm is finite too): the example lies in the full X_0 data class.
Any solution psi (any behaviour at infinity allowed) has sin-mode f(r)=(1/pi)int psi sin(theta) dtheta solving
  f'' + f'/r - f/r^2 = -c/(1+r),  f(1)=0.
General solution f = f_p + alpha r + beta/r, with (variation of parameters, checked symbolically: residual 0, f_p(1)=0)
  f_p(r) = -(r/2) int_1^r c/(1+t) dt + (1/(2r)) int_1^r c t^2/(1+t) dt,
  f_p'(r) = -(c/2) log r + O(1)   (sympy: lim f_p'/log r = -c/2).
alpha, beta cannot cancel log r, so |f'(r)| -> inf like (c/2) log r. Since sup_theta |d_r psi| >= |f'(r)|/... (|f'| <= (1/pi) int |d_r psi| <= 2 sup_theta|grad psi|),
  sup_theta |grad psi(r,.)| >= (c/4) log r - C,  hence sup W|grad psi| >= sup (1+r)(c/4 log r - C) = inf.
In particular no solution with grad psi -> 0 exists; the Newtonian potential K*omega diverges (omega not in L^1, dipole moment int r*r^-1 dr diverges linearly).

Why F3's dipole argument fails: F3 Step 2 needs the dipole density M(r)=int|y2||omega| r dtheta to have cumulative moment o(R) (W^-3 gives sqrt R).
With W^-1, M(r) ~ r (away from the wake W~r), cumulative moment ~ R^2, field ~ R^2/R^2 = O(1) times log -> grows.
Threshold remark (not needed): decay |omega| <~ r^-2 off the wake would give log growth only in grad psi*r, still borderline; W^-1 is far from it.

Consequence: consistent with MID_NORMS N3 / ASM §9.1: grad psi_0 must be carried in X (a_0) and bounded by the k=0 linear inverse (ASM N5.7); it cannot be recovered from d_0. No computation needed or proposed.
Verified: symbolic ODE check (sympy, <1 s). Everything else is hand proof.
