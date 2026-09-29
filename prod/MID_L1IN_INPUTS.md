# mid-lemma1-inputs (prefix mid_l1in_) — pure math, no runs

## Required rigorous enclosures (the forward team supplies these: tail_/spec2_)
All are for the cut mean-plus-orbit field U_R at nu = 0.04 (the exact nu, not 0.0431). Each is a sup over t in [0,T] and x in D:
- a   >= sup |U_R(t,x)|                         (upper bound)
- G   >= sup |grad U_R(t,x)|  (operator 2-norm)    (upper bound)
- G_s >= sup of max(0, -lambda_min(sym grad U_R))   (upper bound; the one-sided form, MID_LEMMA1_v2 (d))
- Omega: a rigorous LOWER bound Om_lo on 2*pi/T.
Constants are monotone: Y0 = a sqrt(G_s/nu) + G increases in (a, G, G_s), and m = k0*Om - Y0 increases in Om. Upper bounds on a, G, G_s and a lower bound on Om therefore suffice. For C_f = 1 + a/(2 sqrt(nu G_s)), the G_s term decreases C_f, so evaluate C_f at the upper bound for a and at a LOWER bound G_s,lo > 0 (or use the unconditional C_f bound below).
The inputs also have to be consistent with MID_EXTERIOR §1(iii): if the uncut U is used, then a >= |U_inf| = 1, and G and G_s are exterior sups (the cut is not admissible there).

## Condition (proved from MID_LEMMA1_v2: ||D^-1||_{L2->L2} <= C_f/(k0 Om - Y0))
||D^-1|| <= 2 at k0  <=>  Y0 + C_f/2 <= k0 * Om_lo.
Largest admissible Y0 at k0 = 40:  Y0_max(40) = 40 Om_lo - C_f/2.
Explicit form: a sqrt(G_s/nu) + G + 1/2 + a/(4 sqrt(nu G_s)) <= 40 Om_lo.
Minimal k0 for a given set of inputs: k0_min = ceil((Y0 + C_f/2)/Om_lo).
The H^-1 variant (MID_L1H) uses the same Y0, with m = k0 Om - Y0 in C_s and K_grad; its "<= 2" condition is far stricter and is not the target here.

## Numbers (INDICATIVE; the inputs are not yet rigorous)
Current estimates: nu=0.04, G_s=2.83, a=1.178, G=3.22, Y0=13.125, C_f=2.75, Om=0.3825.
- Y0_max(40) = 13.925, so the margin is 0.80 in Y0 (6.1%). ||D^-1|| at k0=40 is 1.26.
- A uniform inflation of the upper bounds (a, G, G_s) by a factor s still passes up to s ~ 1.042 (s=1.04 gives 1.93; s=1.05 gives 2.21). This is tight: enclosures must come within about 4% of the estimates.
- Omega sensitivity: Y0_max = 40 Om_lo - 1.375. Om_lo = 0.380 gives 13.825; 0.375 gives 13.625; 0.370 gives 13.425. Omega must be enclosed to about 1e-2 or better.
- Sensitivity: dY0/dG_s = a/(2 sqrt(nu G_s)) = 1.75, dY0/da = sqrt(G_s/nu) = 8.41, dY0/dG = 1. a dominates.
- Fallback: when the enclosures exceed the margin, raise k0. Each +1 in k0 buys Om ~ 0.38 of Y0 (k0=42 gives Y0_max ~14.69, k0=45 gives ~15.84). The cost is the finite block size.

## Status
PROVED: the monotonicity and the k0 condition (algebra on a proved lemma). INDICATIVE: every number. No MORNING_RUNS entry: the closed form is exact given the inputs, and no computation closes a gap here. The gap is the rigorous enclosures, which are forward-team items.
