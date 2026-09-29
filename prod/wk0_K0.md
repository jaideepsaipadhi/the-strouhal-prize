# wk0_K0 — second-order wake f2, kappa2, the k=0 obstruction, off-wake arc

Labels: [P] proved here (given cited inputs), [C] classical/cited, [E] estimate/asymptotic, [open].
Units as wkl_FARFIELD: D=2, U=1, nu=0.04, F~1.4 [E], a=F/sqrt(4 pi nu)=1.975, a^2=3.90, a^3=7.70.
Only checks run: sympy verification of the ODE solution and 1-D quadratures (seconds). No MORNING_RUNS entry.

## (a) Second-order symmetric wake profile f2 — CLOSED FORM

Setting: u = U_e(x) - eps, eps = a x^-1/2 f1(eta) + a^2 x^-1 f2(eta) + ..., eta = y/sqrt(4 nu x),
v from v_y = eps_x (odd), boundary-layer equation u u_x + v u_y = U_e U_e' + nu u_yy.
Deficit is measured from the outer edge velocity U_e = 1 + F/(2 pi x) (the source potential already in U_app).

1. [P] Decoupling. All U_e terms (U_e', (U_e-1) eps_x, eps U_e', U_e' y eps_y) are O(x^-5/2); at order x^-2 the equation is
   eps_x - nu eps_yy = eps eps_x - v eps_y.
   (Correction to wkl_FARFIELD: the sign of v eps_y there must be minus; with it, int eps dy is conserved exactly by the
   quadratic terms, i.e. momentum conservation int u(1-u) dy = const at this order.)
2. [P] Forcing. With g = e^{-eta^2}: eps1 eps1_x - v1 eps1_y = -(1/2) a^2 x^-2 g^2. Hence
   **f2'' + 2 eta f2' + 4 f2 = 2 e^{-2 eta^2}.**
3. [P] Solution. Substituting f2 = e^{-eta^2} eta w reduces it to (eta^2 e^{-eta^2} w')' = 2 eta e^{-2 eta^2}. The homogeneous
   solutions are eta e^{-eta^2} (odd; this is the lateral shift of the wake, excluded by symmetry) and an even solution with tail ~ eta^-2
   (an algebraic 4nu/y^2 tail, which cannot match any outer harmonic field, so it is excluded). The unique even solution with Gaussian decay is
   **f2(eta) = (1/2) e^{-2 eta^2} + (sqrt(pi)/2) eta erf(eta) e^{-eta^2}.**
   Verified symbolically (sympy residual 0). Check: int f2 = sqrt(pi/2) = int f1^2 (momentum) [P].
   f2 > 0. f2 is monotone decreasing in |eta| (checked on a 1e-5 grid on [0,8]; for small eta, f2' = -2 eta^3 + O(eta^5)).
   f2' = -eta e^{-2eta^2} + (sqrt(pi)/2)(1-2eta^2) erf(eta) e^{-eta^2}.
4. **kappa2 = sup|f2|/sup|f1| = f2(0) = 1/2** [P; the fact that the max is at 0 is grid-checked, a trivial enclosure].
   **kappa2' = sup|f2'|/sup|f1'| = 0.42983/0.85776 = 0.501** [grid value; max at |eta| = 1.142; sup|f1'| = sqrt(2) e^{-1/2}].
   The weight factor sqrt(1+2 nu eta^2) raises sup W-weighted f2 only to 0.5003.
5. Consequences for wkl_FARFIELD section 2 (k>=1 bound, U_app without f2) [E]:
   delta'(100) = 0.039*0.5 + 0.083*0.501 = 0.020 + 0.042 = **0.061** (it was "0.12 kappa2").
   eta_k' ~ 1.8-6 for b_k = 30-100, so R ~ 180-600 for eta_k' < 1 (R^-1 rate). This still excludes the harmonic mismatch and needs wkl open item 1.

## (b) The k=0 obstruction W|U-U_app| ~ 0.39 kappa2 (R/100)^-1/2 = 0.195 (R/100)^-1/2

The main fix: **(b1) put f2 into U_app.** It is now explicit, so this costs nothing. The obstruction is exactly the unmodelled a^2 x^-1 f2 term.
After that, the k=0 remainder is third order:

6. [P algebra] Third order. eps3 = a^3 x^-3/2 f3 obeys
   f3'' + 2 eta f3' + 6 f3 = S3 := 6 f2 g - 2 g' int_0^eta f2.
   The operator is resonant with the even mode g'' (adjoint kernel H2 = 4eta^2 - 2). Its solvability gives a log term:
   eps3 = a^3 x^-3/2 [ f3 + (beta ln x + gamma) g''(eta) ], with beta = int S3 H2 / (32 sqrt(pi)) = **0.0361** (quadrature).
   gamma is the virtual-origin shift. It is free: gamma = x0/2 + ..., and it is fixed by the near field, so it must be a fitted or bordered parameter like F and A_k.
   int f3 = int S3/4 = 1.535 (quadrature). This drives an entrainment companion of size O(r^-2) in the outer flow; see (c).
7. [E] Size of the k=0 remainder after (b1), with sup|g''| = 2:
   W|U-U_app| ~ a^3 (2 beta ln R + 2|gamma_err|) R^-1 = **0.556 ln R / R + 0.99 |x0_err| / R**
   -> 0.026 + 0.0099 |x0_err| at R = 100. The vorticity part is one power of x^-1/2 smaller.
   With b_0 = 18.2 (b23sweep48, computed at Re_c, not Re = 50): b_0 delta_0 ~ 0.46 + 0.18 |x0_err| at R = 100.
   **So k = 0 is plausibly sub-unity at R = 100 if x0 is fitted to within ~2 D.** The rate is R^-1 ln R, which is not R^-1 but is enough.
8. The int omega dy = 0 cancellation [P structural, E gain]. Each remainder profile beyond f1 has zero vorticity mass in every cross-section:
   omega is odd for k=0 (symmetry.py: omega_0 is odd in x2), and moreover int g'' d eta = 0.
   This means the gamma and beta modes are pure y-derivatives: g'' = d_eta(g'). In a divergence-form (flux) Y-norm they cost sqrt(4 nu x) times
   sup|g'|/sup|g''| = 0.43 sqrt(4nu x) relative. That is worse at large x, so **the cancellation does not improve the rate in the sup-W norm**.
   It is only useful for the omega row, where it already accounts for the oddness. Weight choice: a weaker k=0 weight W^(1-t) would give rate
   R^-(1/2+t/2) without f2 (up to R^-1 at t=1, i.e. an unweighted k=0 norm). But that k=0 space is exactly where NIGHT_LOG line 251
   (H2 fails in unweighted L2) and the Lemma O0 zero-margin issue sit. **I do not recommend it; (b1) is strictly better.** [E]
9. If f2 is NOT included [E]: b_0 * 0.195 (R/100)^-1/2 < 1 needs R > 100 (0.195 b_0)^2 = **1260 (b_0 = 18.2)**, 3.8e4 (b_0 = 100).
10. Extra k=0 items that (b1) exposes:
   - [P] **The outer companion of f2 must also be in U_app.** The f2 deficit flux a^2 sqrt(2 pi nu) x^-1/2 decays, which drives entrainment:
     v(x, 0+) = -(sqrt(nu)/2) sqrt(pi/2) a^2 x^-3/2. The matching harmonic field (cut along the wake axis, theta in (0, 2pi)) is
     **phi2 = C r^-1/2 sin(theta/2), with C = -sqrt(nu pi/2) a^2 = -0.977**, so |grad phi2| = 0.489 r^-3/2.
     Its u component vanishes on the wake axis, so it does not disturb the inner problem at this order. Without phi2, W|U-U_app| upstream
     ~ sqrt2 * 0.489 R^-1/2 = 0.069 (R/100)^-1/2: the same bad rate reappears off-wake. In U_app, write it through psi (the conjugate
     psi2 = C r^-1/2 cos(theta/2) ...) so that U_app stays divergence-free. Near the cut, blend it with the inner stream function (standard composite).
   - [E] Mean-flow Reynolds stress from the harmonics: forcing -d_y <u'v'> ~ A1^2 exp(-2 nu Omega^2 x) (decay length ~85). Its k=0 response is
     O(1.6e-2 * e^{-R/85}) times a W factor, i.e. ~5e-3 * O(1) at R = 100 (NIGHT_LOG K_ext A1^2 = 1.57e-2). This is not negligible against the
     budget after b_0. **Recommendation:** add the explicit quadratic Oseen response of the w_app,k modes to U_app,0 (Gaussian integrals). [open]
   - [P] Parameter mismatch. The (F - F_app) term of wkl point 5 also hits f2, but at relative size 2 dF/F times 0.195 -> small.

## (c) Upstream and lateral arc of r = R

11. [P] Partition. Wake sector A: |theta| <= theta*, with eta*^2 = R sin^2(theta*)/(4 nu cos(theta*)) = 36, i.e. theta* ~ 0.24 at R = 100.
    y/x <= 0.25 there, so the boundary-layer expansion's own O(y^2/x^2) error is an [E] correction of order 6%. Off-wake sector B is the rest;
    there the Gaussian factors are <= e^{-36}.
12. [C/E] Vorticity in B. The Oseen kernel carries exp(-(r-x)/(2nu)), with s = r - x >= R theta*^2/2 ~ 2.9 at theta*, so the factor is <= e^{-36},
    and e^{-1250} at theta = pi/2. So W|omega - omega_app| <= ~R * 1e-15: negligible. This holds for every k (the harmonic kernels have the same
    exponential factor, times e^{-nu k^2 Omega^2 x}).
13. Velocity in B is potential up to e^{-36}: U - U_app = grad(phi - phi_app). With U_app containing the source (F/2pi) log r and phi2 of item 10:
    - Gamma_0 = 0 for k=0: [P] given the orbit symmetry (omega_0 odd in x2).
    - The remainder is dipole d.x/r^2 plus the f3 companion (flux a^3 * 1.535 * sqrt(4nu) x^-1 -> harmonic term O(r^-2), coefficient ~1.2 [E])
      plus the log-mode companion (zero flux, so higher order).
    - Upstream W ~ sqrt((1+R)(1+2R)) ~ sqrt2 R, lateral W ~ R. So **W|U-U_app| <= sqrt2 (|d| + ~1.2) R^-1 ~ 0.014 (|d| + 1.2) at R = 100** [E].
      |d| is the potential dipole moment. It is O(1) (the bare cylinder gives 1 in these units) [E]; a rigorous value needs the Oseen
      representation formula [open]. This piece decays like R^-1; times b_0 = 18 it is 18*0.014(|d|+1.2) = 0.25(|d|+1.2) ~ 0.55 at R = 100 for |d| = 1 [E].
    - k>=1 on the arc: potential parts O(1/r) from the oscillating force F_k must be in w_app,k. Remainder O(R^-2)|harmonic multipole| [E, open].
14. Without phi2 the arc is the worst k=0 piece (0.069 (R/100)^-1/2). With phi2 it is R^-1.

## Verdict
- [P] f2 is in closed form, kappa2 = 1/2, kappa2' = 0.501; there is no resonance at 2nd order; the 3rd order has a log resonance with beta = 0.0361.
- [E] With f2 + phi2 (+ fitted x0) in U_app: delta_0(R) ~ (0.556 ln R + 1.4 |d| + 1.7 + 0.99 |x0_err|)/R + RS. At R = 100 that is
  ~0.04-0.07 (|d| ~ 1, x0 fitted), and b_0 delta_0 ~ 0.7-1.3. **Marginal at R = 100; clearly < 1 for R >= 200-300.** Without f2: R >= 1260.
- Not rigorous: the whole expansion is formal (wkl section 2, Rigour: a supersolution / a-posteriori enclosure of U - U_app is still open).
  Also formal: the dipole d, x0, the RS mean correction, and b_0 at Re = 50.

## What remains
1. [open] Rigorous enclosure of U - U_app (the formal expansion -> a weighted a-posteriori bound).
2. [open] d (dipole) and x0 (virtual origin) as bordered or fitted unknowns with bounds; the k>=1 potential companions.
3. [open] The quadratic RS correction to U_app,0.
4. wkl open item 1 (certified inverse of Oseen + wake drift) is unaffected and still blocks Route B.
