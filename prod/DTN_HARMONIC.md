# THE R_c = 24 vs 46.7 PROBLEM: THE OUTER OPERATOR IS THE STEADY ONE AT EVERY HARMONIC

## The finding

oseen_rows.build(g, M, nu) takes nu and NOTHING ELSE. Both DtN operators -- Lam (OS['lam_op'], the psi
row) and Q (OS['Q'], the omega row, from omdtn.py) -- are built from nu alone. apply_outer_k then does
handle the k-dependence of the DATA (the free-stream term and the drag source appear only at k=0; its
docstring warns exactly about that leak), but it applies THE SAME STEADY OPERATOR Lam and Q to every
harmonic.

So the guard that was built protects against steady DATA leaking into k >= 1. The steady OPERATOR was
never guarded, and it leaks into every harmonic.

## Why that is not a small error

The exact far-field symbol for temporal harmonic k, from the mixed representation, is

    gam_k(xi_1) = sqrt( xi_1^2 + 2 i lam xi_1 + i k Om ),        lam = 1/(2 nu) = Re/4,

and what the code applies at every k is gam_0 = sqrt(xi_1^2 + 2 i lam xi_1), the k = 0 symbol. The
difference is the i k Om term, and AT xi_1 = 0 it is the whole thing:

    gam_0(0) = 0,        gam_k(0) = sqrt(i k Om) = sqrt(k Om/2)(1 + i)  != 0.

Ratio gam_k/gam_0 = sqrt(1 + k Om/(2 lam xi_1)) for small xi_1: it is 1.026 at xi_1 = 0.16 (the
shortest streamwise scale a R_n = 20 domain represents), and it DIVERGES as xi_1 -> 0. The crossover
is at xi_1 ~ k Om/(2 lam) = 0.017 at Re = 47 (lam = Re/4 = 11.7), i.e. streamwise scales beyond 2 lam/(k Om) ~ 120 radii.

And that is exactly where the mode lives. The streamwise decay length of harmonic k is
8 lam^3/(k Om)^2 = Re^3/(8 k^2 Om^2), which at the Hopf point (Re ~ 47, Om ~ 0.4) is ~6.5e5 radii. The
mode's dominant xi_1 content is ~1e-5, five orders BELOW the crossover. Essentially all of the mode's
mass sits at scales where the applied symbol is not approximately wrong but qualitatively wrong --
gam_0 says "no decay", the truth says "decay at rate sqrt(k Om/2) ~ 0.44".

The domain cannot represent those scales; the DtN exists precisely to account for them; it accounts
for them with the wrong symbol.

## It explains the diagnostic pattern, which nothing else does

  drag      1.4178 vs literature ~1.4   RIGHT -- drag is k = 0, where the steady symbol IS exact
  Strouhal  0.128-0.129, in band, smooth RIGHT -- a near-wake frequency, insensitive to the far field
  growth    Re_c = 24 vs 46.7            WRONG -- k = 1, where the symbol is the steady one

## Direction of the error matches too

|gam_0| < |gam_k| wherever the correction bites, so the applied condition imposes LESS decay than the
truth: the boundary lets the disturbance persist instead of radiating it away. Less damping means a
spuriously destabilised operator, i.e. Re_c TOO LOW. Observed 24 against 46.7.

## The fix, and why it changes the problem type

Replace xi_1^2 + 2 i lam xi_1  ->  xi_1^2 + 2 i lam xi_1 + lam_e  in the construction of Lam and Q,
where lam_e = sigma + i Om is the EIGENVALUE. For the periodic-orbit solve lam_e = i k Om and the
symbol is known once Omega is; for the Stage B EIGENVALUE problem lam_e is the unknown, so the DtN
becomes a NONLINEAR eigenvalue problem.

Solve it by fixed point, which costs one existing eigen-solve per iteration:

    lam_e^(0) = the current (steady-DtN) eigenvalue
    repeat:  build Lam, Q with gam = sqrt(xi_1^2 + 2 i lam xi_1 + lam_e^(n))
             solve the generalised eigenproblem -> lam_e^(n+1)
    until |lam_e^(n+1) - lam_e^(n)| < tol

No domain enlargement, no new grid, R_n = 20 and M = 56 unchanged.

## What this predicts, and how it can be falsified

  1. Re_c must move SUBSTANTIALLY and UPWARD at fixed R_n = 20, M = 56. If it barely moves, this
     mechanism is not the cause and the domain-size hypothesis returns.
  2. Drag must NOT move (it is k = 0, untouched).
  3. Strouhal must move only slightly.
  4. It also predicts the R_n scan was never going to fix this: 20 -> 40 -> 80 is progress from 20 to
     80 out of 6.5e5. RUN_RN_SCAN2.sh should be DEPRIORITISED, not run.

## Honest counterargument, stated rather than buried

At the scales the R_n = 20 domain actually resolves, the symbol error is only ~2.6%. The argument
above says that is irrelevant because the DtN's job is the EXTERIOR content, which runs to xi_1 -> 0
where the error is total. But a 2.6%-at-the-boundary error producing a factor-2 shift in Re_c is a
strong claim, and it is not proved here -- it is a mechanism plus a matching diagnostic pattern.
Prediction 1 is the test.


## CORRECTION (Sept 24): lambda convention
This file wrote lam = Re/2 in the symbol. That is WRONG. The operator is nu*Delta - d_1 = nu(Delta - 2 lam d_1)
with lam = 1/(2 nu) = Re/4, which is what the code uses (omdtn.py: lam = 1.0/(2*nu)) and what HOPF_ROUTE.md
uses. At Re = 50, lam = 12.5, not 25. The z_e figures quoted here were computed with the correct lam = Re/4
convention by omdtn_e.py, so the numbers stand; only the symbol line was mislabelled.
