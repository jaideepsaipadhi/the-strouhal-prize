# 445 — quantitative Hopf / Lyapunov-Schmidt route at Re = 50: scoping verdict = does not close

Idea: get the orbit as the Hopf branch from Re_c ~ 46.6, certifying only steady objects (U, critical eigenpair,
resolvents of the STEADY operator at k Omega), so the linearisation is block-diagonal in k.

Two independent obstructions, both with numbers in hand:
1. Local reach.  Normal-form validity needs eps << base state; the Landau arc (c ~ 2e-2) put the asymptotic reach at
   dRe <~ 0.05; Re = 50 needs dRe ~ 3.4.  Orbit data agree it is not weakly nonlinear: harmonic ratios
   |c_2|/|c_1| = 0.17, |c_3|/|c_2| = 0.28; sup|v_1| = 0.27, sup|v_2| = 0.04 (r <= 30, converged coupled orbit Lg6).
2. Complement contraction.  Any LS/Neumann split about a time-independent flow needs
   theta = ||L_k^{-1}|| * (coupling through v_1) < 1 on the complement.  With complement resolvent bounds ~50-100
   (ledger B-round, FD 52-100; slow amplitude direction removed) and 2 sup|v_1| ~ 0.54 (times a gradient factor >= 1),
   theta ~ 25-55.  Same verdict as the Sept ledger (round 6: block-diagonal Neumann broken, theta 40-100).
=> the time-periodic coupled inverse cannot be avoided at Re = 50; Re cannot be lowered (prize window starts at 50,
   Re_c ~ 46.6 lies outside).  Cost must be cut on the inverse certificate itself (core size, norms).
