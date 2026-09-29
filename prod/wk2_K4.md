# wk2_K4: third-order forcing re-derived, fourth-order wake f4 and kappa4, the momentum flux and d, Option II delta0

Labels:
- [P]: proved, given the cited inputs.
- [P-sym]: exact sympy evaluation.
- [P-num]: a rigorous inequality chain whose numbers are computed in double precision without directed rounding. The quadrature and rounding error is checked at the 1e-10 level, but it is not interval arithmetic.
- [E]: estimate. [E-num]: a numerical value with no enclosure. [open]: not done.

Units follow wk0/wk1: nu = 0.04, F = 1.4 [E], a = F/sqrt(4 pi nu) = 1.97466, m = F/(2 pi) = 0.22282 (source strength), c* = cos(0.24).

Files:
- `wk2_sym.py` (sympy, about 1 min) derives the whole hierarchy from a deficit stream function. It does not reuse any hand-derived quadratic form. Output goes to `wk2_sym4.pkl`.
- `wk2_num.py` (numpy, about 5 s) does the Hermite-function solves and enclosures. Output goes to `wk2_coeffs.npy`.

No MORNING_RUNS entry was needed.

## (a) S3 re-derived independently; sign of beta; a missing third-order piece

Method [P-sym]. Take Psi = sqrt(4 nu x) * sum_n a^n x^{-n/2}(P_n + ln x Pi_n), with eps = Psi_y, v = Psi_x - U_e' y, u = U_e - eps and U_e = 1 + m/x. Substitute into
u u_x + v u_y - U_e U_e' - nu u_yy [- nu u_xx] and collect powers of x^{1/2} and ln x.
- Order 2 residual: 0 with wk0's f2 [P-sym].
- Order 3, a^3 part: the residual is (1/4)(f3''+2eta f3'+6f3) - beta h - S3/4, with h = g''. So **L3 f3 = S3 + 4 beta h, S3 = 6 f2 g - 2 F2 g'**. This is exactly wk0 item 6 [P-sym].
- Solvability [P]: the adjoint kernel is H2 and int h H2 = 8 sqrt(pi). This gives beta = -int S3 H2/(32 sqrt pi). sympy gives int S3 H2 = 2 sqrt(pi/3) exactly, so **beta = -1/(16 sqrt3) = -0.0360844 CONFIRMED** in the convention eps3 = a^3 x^{-3/2}[f3 + (beta ln x + gamma) g''].
  wk0's "+0.0361" had the wrong sign (its formula lacks the minus). wk1 is correct.
- **int f3 = int S3/4 = sqrt(3 pi)/2 = 1.5349901 CONFIRMED** [P-sym; numerically 1.53499006192].

**New [P-sym]: wk0/wk1's order-3 hierarchy is incomplete.** At order x^{-5/2} there are two more forcings.
1. The edge-velocity (source) terms, with coefficient a*m. wk0 item 1 put them "at x^{-5/2}", but that IS the third-order level. Their exact solution, verified by sympy with residual 0, is
   **eps3m = a m x^{-3/2} [ -2 g + (1/4) ln x g'' ]**.
   So the true log coefficient is a^3 beta_eff with **beta_eff = -1/(16 sqrt3) + m/(4a^2) = -1/(16 sqrt3) + nu/(2F) = -0.03608 + 0.01429 = -0.02180** (F = 1.4). The source cuts the log term by 40%.
   This piece also changes the third-order flux and so the phi3 companion: **B = (a^3/2)sqrt(3nu/pi) - 2 a m sqrt(nu/pi) = 0.7524 - 0.0993 = 0.6531** [P given F].
2. Streamwise diffusion nu u_xx (coefficient a*nu). This is the full linear correction, since the Oseen wake part carries no pressure. Its solution is **eps3nu = a nu x^{-3/2} g''''/16** [P-sym]. It has no log (its H2 projection is 0) and zero flux.

Size if these are omitted from U_app, at R = 100 in sector A:
- a m part: a m (2 + ln R/2) sqrt(1+R)(Rc*)^{-3/2} = **0.0199** [P, given H and F].
- a nu part: 6.2e-4 [P].

Both are closed form and must go into Option II.

## (b) Fourth order: S4, f4, the log mode, kappa4

Ansatz (wake centred at x0, so gamma = 0; see below):
eps4 = a^4 x^{-2}[f4 + ln x phi4] + a^2 m x^{-2}[f4m + ln x phi4m] + O(a^2 nu x^{-2}).
Here L4 = d^2 + 2 eta d + 8. On even functions it has no kernel: the eigenvalues of p'' - 2 eta p' + 6p are 6 - 2m != 0 for even m. So there is no new resonance and the solution is unique [P].

From the sympy residual (the exact expressions are in wk2_sym4.pkl) [P-sym]:
- a^4 log part: **L4 phi4 = -2 c4L, with c4L = (sqrt3/6)(eta^2 - 1) e^{-2 eta^2}**. This equals beta * (-8)(eta^2 - 1) e^{-2eta^2}, i.e. it is generated purely by the beta ln x g'' term of eps3.
- a^4 non-log part: **L4 f4 = S4 := 4 phi4 - 4 c40(f2, F2, f3, F3)**. The "+4 phi4" is the d/dx ln x term. c40 contains e^{-4eta^2}-weighted products of erf(eta), erf(sqrt2 eta), F3 and f3; see wk2_sym.py for the full expression.
- a^2 m parts: L4 phi4m = -4(eta^2 - 1)e^{-2eta^2}, and L4 f4m = 4 phi4m - (2eta^2 + 18 + sqrt(pi) eta(2eta^2 + 11) e^{eta^2} erf(eta)) e^{-2eta^2}.
- x0 and gamma terms [P, by linearity]: in the non-centred frame, eps3 carries gamma h. This replaces ln x by (ln x + gamma/beta) in both the eps3 and eps4 log slots. So f4 -> f4 + (gamma/beta) phi4, and the translation also produces a^2 x0 (f2 + eta f2'/2) x^{-2}. With the wake centred at the bordered x0, both vanish. That is the convention used here and the one wk1 2.6 used.

Numerical solve [P-num]:
- Orthonormal Hermite functions psi_m, m <= 200, on the grid |eta| <= 13 with h = 0.0025. f = e^{-eta^2/2} sum d_m psi_m and d_m = c_m(S)/(lambda0 - 2m).
- Checks: the resonant coefficient of S3 + 4 beta h is 1e-16. The momentum identity **int f4 = int(2 g f3 + f2^2)** holds to 5e-13 (2.6768066), which is an independent check of S4. int phi4 = -2 beta sqrt(pi/2) = 0.0904497, which also checks. The Parseval defects are 3e-11.

Enclosure method [P-num]. On [grid max, grid max + (h/2) Lip + tail]:
- Lip comes from Cramér (|psi_m| <= 1.086435 pi^{-1/4}) applied to the derivative coefficients. This uses sqrt(1+2 nu eta^2) e^{-eta^2/2} <= 1.
- tail = K pi^{-1/4} sqrt(|Parseval defect| + 1e-10) (sum_{m>200} (lambda0 - 2m)^{-2})^{1/2}, which is **<= 3.6e-7** for every profile.

| profile | sup W|.| = sup sqrt(1+2nu eta^2)|.| | value at 0 |
|---|---|---|
| f3 (<f3,H2> = 0) | [0.888391, 0.890601]; unweighted sup|f3| in [0.888391, 0.890253] | 0.8883908 |
| f3' | sup|f3'| in [0.771530, 0.775684] | (max at eta = 0.64) |
| **kappa4 = sup W|f4|** | **[0.967705, 0.974609]** (max off-centre) | 0.8883908 [E-num: equals f3(0) to 1e-13, unexplained] |
| phi4 (log mode) | [0.072183, 0.072992] | 1/(8 sqrt3) = 0.0721688 |
| f4m | [2.440857, 2.461216] | -13/6 [E-num] |
| phi4m | [0.500101, 0.505700] | -1/2 [E-num] |

These confirm wk1's f3 numbers (0.8884, 0.772) and now enclose them.
**Rigorous upper bound: kappa4 <= 0.9747 [P-num].** The earlier guess "kappa4 = O(1)" is confirmed.

Omitted at order 4 [E]:
- the a^2 nu terms: nu u_xx on eps2, the cross-wake pressure from the nonlinear y-momentum, and the pressure of phi2 inside the wake (outer u ~ -(3/4) C x^{-5/2}|y|, which gives a linear-in-|eta| matching term at order 4);
- relative size nu/a^2 = 0.010 and sqrt(2 pi) nu/a^2 = 0.026 of the a^4 terms, i.e. <= ~5e-4 in delta0 at R = 100.

These are not solved here [open]. Hypothesis H also covers them.

## (c) The momentum-deficit flux and the dipole d: CONFIRMED independent [P given the expansion, i.e. H]

- The time-averaged momentum flux through r = R is exactly independent of R, because the orbit is periodic and the annulus carries no force. So the drag relation is its R -> infinity limit.
- Split the flow on r = R into the potential part (source m, phi2, phi3, dipole d, ...) and the wake-deficit sector.
- Potential x potential: Blasius residues. d enters w'^2 only at z^{-2} (d with the stream) and z^{-3} (d with m), and neither has a residue. So the contribution is **exactly 0** at every R (wk1 4.1).
- d x wake deficit (the term wk1 did not treat): the flux integral contains int_wake [2 u_d eps + (v_d terms)] dy.
  - On the wake, u_d = -d/x^2 (1 + O(eta^2 nu/x)) and v_d = O(d y/x^3).
  - int eps dy = F + O(x^{-1/2}).
  - So this contribution is -2 d F R^{-2} + O(d R^{-5/2}), which tends to 0.
  - The viscous stresses of u_d are O(nu d R^{-3}) times a length R, which also tends to 0.
- Because the total is R-independent while every d-dependent piece is O(R^{-2}), **the momentum balance fixes F and is independent of d** [P, modulo the decay rates asserted by H].
- Energy: the head deficit p + |u|^2/2 - H_inf is nonzero only in the wake, where it is O(eps). The d contribution is int_wake (H - H_inf) u_d.n + ∮ H_inf u_d.n. The second term is 0 because a dipole has no flux. The first is O(d R^{-2} F), which tends to 0. **So the energy balance is independent of d too.**
- d first enters the inner wake problem at order 5, via U_e = 1 + m/x - d/x^2 [P]. This is consistent with kappa4 being free of d.
- **Conclusion: d must be a bordered unknown (wk1 4.2 recipe). No balance law bounds it.**

## (d) Option II delta0 at R = 100 (everything [P] except H; F = 1.4 [E])

U_app, Option II* (all closed form or explicit series):
- the wake terms f1, f2, f3 + beta ln x g'', **and the new eps3m, eps3nu**;
- the potentials phi2 and phi3 with **B = 0.6531**;
- **a new order-4 flux companion** of the degree -3/2 (log-modified) cut type, with flux q4 = a^4 sqrt(4nu)(2.6768 + 0.0904 ln x) + a^2 m sqrt(4nu)(-7.1021 - 0.6267 ln x);
- x0 and d bordered.

Sector A (wake):
- Order-4 remainder by the triangle inequality: sqrt(1+R)(R c*)^{-2}[a^4(0.97461 + 0.07300 ln R) + a^2 m(2.46122 + 0.50570 ln R)] = **0.0257 [P | H]**. The a^4 part alone is 0.0212.
  - The combined profile is smaller because f4 and f4m partly cancel: 0.0163 [E-num, grid].
- Plus a^2 nu terms <= ~5e-4 [E], plus 0.0128|dx0| + 0.0020|dd| [P, wk1].
- If eps3m is left out: +0.0199. If the phi4 companion is left out: +~1e-3 in A.

Sector B (arc):
- 0.01425|dd| + 0.0043|dx0| [P, wk1].
- Without the phi4 companion: +0.0164 [P-num | H] (0.75 |q4| R^{-5/2} sqrt((1+R)(1+2R)), q4 = 15.34). **So that companion is required.**
- Next multipoles O(R^{-2}) under the weight: [E] <= ~1e-3.

Also:
- the Reynolds-stress (RS) mean correction: ~5e-3 [open, wk0 item 10].
- The error from the difference between the gamma normalisation and the x0 translation is also bordered (it sits in x0).

**Result (max over sectors):**
- With dx0 and dd inside a small Newton radius: **delta0 ≈ 0.026 [P | H] (+RS ~0.005 [E]) → b0 delta0 ≈ 0.47–0.56 with b0 = 18.2 [E]**.
- With the old assumption |dx0|, |dd| <= 1: delta0 <= 0.0257 + 0.0128 + 0.0020 + 5e-4 = 0.041, so b0 delta0 ≈ 0.75 [E].
- wk1's Option II (no eps3m, no phi4 companion): delta0 ≈ max(0.046, 0.031) → b0 delta0 ≈ 0.84–1.1, which is marginal.

**So Option II closes below 1 only with the two new additions.** The rate is ln R / R^{3/2} (sector A) and R^{-3/2} (B, after the phi4 companion).

## Verified vs estimated
- [P-sym]:
  - S3 and its sign convention; beta = -1/(16 sqrt3); int f3 = sqrt(3pi)/2;
  - the order-3 source piece eps3m = a m x^{-3/2}(-2g + ln x g''/4), so beta_eff = -1/(16 sqrt3) + nu/(2F);
  - eps3nu = a nu x^{-3/2} g''''/16;
  - the S4 forcings (a^4, a^2 m, log and non-log); the gamma/x0 structure at order 4.
- [P-num]: kappa4 <= 0.9747; sup|f3| in [0.88839, 0.89025]; sup|f3'| in [0.77153, 0.77568]; the phi4, f4m and phi4m bounds; the Hermite tail <= 3.6e-7.
- [P | H]: the (c) independence from d; the delta0 term bounds.
- [E]: F = 1.4, b0 = 18.2 (at Re_c), the a^2 nu order-4 terms, RS, the higher multipoles; the combined-profile value 0.0163.

## What remains
1. [open] Hypothesis H, the a-posteriori enclosure of U - U_app. This is still the blocker for a genuine [P] on delta0.
2. [open] Solve the a^2 nu order-4 terms, including the phi2 pressure's linear-|eta| matching term. They are small (<~5e-4) but not proved.
3. [open] b0 at Re = 50 (odi_INV: H-b), and the RS mean correction.
4. Implement in U_app: eps3m, eps3nu, B = 0.6531 and the phi4 flux companion (all explicit).
