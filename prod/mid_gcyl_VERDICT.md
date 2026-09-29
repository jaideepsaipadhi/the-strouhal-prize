# mid-grad-cylfac (prefix mid_gcyl_): does the gradient row (a0, b0) carry 1+C_B or an O(1) factor?
k=0, nu=0.04, a=1/(2nu)=12.5, R=25, W^2=(1+r)(1+d), g_m as in mid_cylcorr_LEMMA / mid_cylcorrgrad_LEMMA.

## 0. Verdict
Not decided by any proved bound yet. What is now settled:
(i) The alpha route (the referee's recommended way to delete 1+C_B) CANNOT supply an O(1) factor. Its l1 coordinates are exponentially ill-conditioned (Lemma 1). This also undercuts the accepted "additive 5.1011" e-row fix.
(ii) The only robust route is the trace route (Lemma B type). Along it the true constant looks O(1) (about 1.4 for e, about 1.8 for gradients, from float evidence in Section 3). The proved constant is C_B = 18.10 (27.6 with the 1), and Lemma B's barrier floor of 17.4 is a limit of the method, not of the operator.
(iii) Budget threshold (from mid_k0lip, Lip 4.666 or 3.167): the cap 1/(2 B^2 Lip) >= 1e-10 requires B <= 3.27e4 or 3.97e4. With B_P = 7e3, the gradient rows may carry a factor of at most about 4.7 (or 5.7). 27.6 FAILS; the evidenced true values of about 1.4 to 1.8 PASS.
So the budget closes at 1e-10 iff a sharp trace-extension lemma is proved with a constant <= ~4.7, for both the W and the W^2-gradient versions. This is a well-posed, purely analytic target.

## 1. Lemma 1 (alpha coordinates are ill-conditioned) [PROVED, exact]
On r = R, g_m(R,theta) = e^{-aR(1-cos theta)} e^{i m theta}. Hence for omega = sum alpha_m g_m:
  |omega(R,theta)| <= e^{-aR(1-cos theta)} ||alpha||_1,   i.e.   ||alpha||_1 >= e^{aR(1-cos theta)} |omega(R,theta)|   for every theta.
Upstream the factor is e^{2aR} = e^{625}.
Graf example [PROVED form, float values]: the field of a source at y = (-rho, 0), e^{a(x1-y1)} K0(a|x-y|), has alpha_m = e^{a rho} e^{aR} K_m(aR) I_m(a rho). So ||alpha||_1 ~ e^{2 a rho} x (field size). Ratio ||alpha||_1 / sup_{r=R}|field| (mpmath, |m|<=60):
  rho = 0.5: 2.7e5;  1: 7.5e10;  2: 5.6e21;  5: 2.4e54.
The ratio grows because the alternating m-sum cancels heavily. Consequence: ||A_alpha||_{Y->l1} is at least this ratio times the exterior response to data near the upstream side of the body. Even at the body surface this is about 2.7e5, far above the ~658 that the b0 row could afford (39.06 ||A_alpha|| + 7e3 <= 3.27e4). Lemma HG's additive constants (12.16 to 39.06) are correct, but they multiply a huge ||A_alpha||. The same applies to the e-row's +5.1011 ||A_alpha||, and to beta (Lamb-Oseen chi-coordinates), which have the same trace structure.
Fix direction: any coordinate norm on the homogeneous part must be equivalent to sup_{r=R} W|trace|. This is exactly the trace route.

## 2. Trace route for gradients [PROVED reduction]
L = d1 - nu Delta has constant coefficients, so d_j omega_c is again a homogeneous exterior Oseen solution that decays at infinity. Lemma B therefore applies verbatim:
  sup W|grad omega_c| <= C_B sup_theta W(R,theta)|grad omega_c(R,theta)|.
The b0 row needs the W^2 version. That needs a W^{-2}-type supersolution: OPEN, and C_B^{(2)} is MISSING. The trace also needs the normal derivative, which the Dirichlet data do not give; it must come from the DtN row. The tangential part is |d_T omega_c| = |d_T omega_P| <= b_P/W^2 exactly. The same reduction applies to a0 via u_c = grad^perp psi_c, but the harmonic part needs its own (Section 3 of mid_cylcorrgrad) potential bound.

## 3. Evidence that the true constants are O(1) [ESTIMATED, float grid, not a proof]
These use the exact homogeneous fields G_y = e^{a(x1-y1)} K0(a|x-y|) with sources |y| in {0.5, 5, 15, 24} and 7 angles each. The exterior grid is r in [25, 1e5] with the downstream half-plane included.
- sup_{r>=R} W|G| / sup_{r=R} W|G| <= 1.373 (worst case: upstream source at rho = 24).  Script: mid_gcyl_ratio.py (<10 s).
- sup_{r>=R} W^2|grad G| / sup_{r=R} W^2|grad G| <= 1.807.  Script: mid_gcyl_ratio_grad.py (<20 s).
Heuristic: data placed where W(R,theta) is small (downstream) produce wake fields with W|omega| ~ const. Data placed where W is large are down-weighted. Neither mechanism produces a factor of about 18.
Caveat: single sources are not the extremal traces. Sign-changing superpositions could be worse. This is a lower bound on the true constant, not an upper bound.

## 4. What remains
(1) A sharp trace-extension lemma with constant <= ~4.7 (W) and a W^2-gradient analogue. Possible methods: an improved barrier (for example a (1+d)^{-1/2} barrier combined with a downstream-adapted angular factor), or a Poisson-kernel representation e^{ax1} x (Bessel-K Poisson kernel), with an L1 bound on the kernel weighted by W(x)/W(R,theta').
(2) The DtN-supplied normal-derivative trace for the gradient rows.
(3) Withdraw or requalify the alpha-route e-row claim (the additive 5.1011 is valid only with ||A_alpha|| bounded, which Lemma 1 shows is exponentially large).
No MORNING_RUNS entry: the Section 3 evidence cannot close a gap, because it gives lower bounds only.
