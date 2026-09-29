# wxi_INVERSE — wake-linearised exterior operator T_R' in parabolic similarity variables (item wake-exterior-inverse)

Labels: [P] proved (for the stated model), [C] classical/cited, [E] estimate or uncertified float, [open].
Code units (B): nu = 0.04, Omega = 0.38249, F ~ 1.4 [E], a = F/sqrt(4 pi nu) = 1.975, d(x) = a x^{-1/2} (0.197 at x = 100).
Inputs: wkl_FARFIELD sections 1-3, exk sections 1-4, cuom section 1.
Computation: one float Hermite-Galerkin check, wxi_model.py (seconds per k, not certified). No MORNING_RUNS entry (section 7).

## 0. Summary
1. **[P, model] Exact reduction.** Take the far wake (x >~ R, |y| ~ sqrt(nu x)), the envelope ansatz zeta = e^{-ik Omega x} x^{-1/2} g(tau, eta), tau = log x and eta = y/sqrt(nu x). The harmonic-k wake-linearised vorticity equation then becomes
   d_tau g = L g - c e^tau g - i gamma(tau) phi0 g - i beta phi2 K_kt(tau) g + h + (O(d) remainders),
   with L = d_eta(d_eta + eta/2) (Ornstein-Uhlenbeck, Fokker-Planck form) and the quantities
   - c = nu k^2 Omega^2,
   - gamma = k Omega a e^{tau/2} (wake drift),
   - beta = a/(2 sqrt nu) = 4.94 (base vorticity),
   - kt = k Omega sqrt(nu x),
   - K_kt = convolution with e^{-kt|eta|},
   - phi_n = d_eta^n e^{-eta^2/4}.
2. **[P] Spectrum.** L is self-adjoint in L^2(e^{eta^2/4}), with spectrum {-n/2} and eigenfunctions phi_n.
3. **[P] The drift phase term is skew.** i gamma phi0 is a multiplication by an imaginary function, so it is skew-adjoint in L^2(w). It is **not small**: it gives a phase slip of ~13/k rad over the attenuation length. In kernel norms it would be a perturbation of relative size ~0.197 x 65/k (section 3). It costs **nothing** in the energy norm, however. So the drift must not be treated as a perturbation in the X->Y operator norm. It should be absorbed exactly, as a skew term.
4. **[P] Base-vorticity term.** It has two exact limits.
   - kt -> 0: it is the rank-one nilpotent map g -> i beta <g> phi2, with B^2 = 0. It is Hermite-triangular (mode 0 -> mode 2), so the spectrum stays exactly {-n/2 - c x}. The only effect is an explicit transient.
   - kt -> inf: it is i beta (2/kt) phi2 g, a skew imaginary potential, which again has no energy cost.
   In between it is neither. Its matrix norm is 2.50 beta at kt = 0, 0.66 beta at kt = 0.77 (x = 100, k = 1) and 0.34 beta at kt = 2 [E float].
5. **[E] Model inverse (Hermite Galerkin, N = 24).** The propagator norm and the integrated solution-operator norm sup_tau int ||S(tau, sigma)|| d sigma, for Oseen-e1 vs the full model (drift and base vorticity exact):

| R | k | int ||S|| Oseen | + drift | + base vort. | both | max ||S|| (all four) |
|---|---|---|---|---|---|---|
| 100 | 1 | 0.578 | 0.515 | 0.584 | 0.609 | 0.99-1.00 |
| 100 | 2 | 0.240 | 0.229 | 0.240 | 0.234 | 0.98 |
| 100 | 3 | 0.130 | 0.127 | 0.130 | 0.128 | 0.97 |
| 100 | 5 | 0.055 | 0.055 | 0.055 | 0.055 | 0.96 |
| 400 | 1 | 0.240 | 0.229 | 0.240 | 0.234 | 0.98 |

   **In the model, the exact wake terms change the exterior inverse by at most +5.4% (k = 1, R = 100), and by less for larger k or R.** The mechanism is that the damping c x = 0.585 k^2 (x/100) already exceeds 1/2 at x = R = 100. The neutral OU mode 0, the only one that B can pump, is therefore killed before the transient grows.
6. **Bound stated honestly.** b_k' := ||T_R'^{-1}||_{Y->X_k} <= b_k (1 + epsilon_k), with epsilon_1 ~ 0.06 and epsilon_k < 0.03 for k >= 2 **[E, model; not a certificate in exk's X_k -> Y norms]** (section 5 lists the gaps).
   NK closure (k >= 1): b_k' delta'(R) < 1, with delta'(R) ~ 0.122 kappa2 (100/R) [E, wkl]. This requires **R > 12.9 kappa2 b_k**, i.e. **R ~ 390-1290 kappa2 for b_k = 30-100**. It does **not** close at R = 100 (eta' ~ 3.9-13 kappa2).
   k = 0 is not covered (section 6).

## 1. Derivation [P algebra; E for the boundary-layer truncation]
Linearised vorticity equation for harmonic k (time factor e^{ik Omega t}):
 ik Omega zeta + (e1 + w_app).grad zeta + v.grad omega_app - nu Delta zeta = f,  with v = BS(zeta).
Wake data (wkl section 1): 1 + w1 = 1 - a x^{-1/2} phi0(eta), and d_y omega_app = a nu^{-1} x^{-3/2} phi2(eta).
Substitute zeta = e^{-ik Omega x} x^{-1/2} g:
- ik Omega zeta - ik Omega (1 + w1) zeta = ik Omega a x^{-1/2} phi0 zeta. After multiplying by x^{3/2} this is the drift term i gamma phi0 g (sign convention absorbed).
- -nu d_xx acting on the phase gives + nu k^2 Omega^2 zeta, which is the damping c x in tau-time. The cross term 2 i nu k Omega d_x(envelope) is O(nu k Omega / 1) relative to d_x, and is dropped [E].
- nu d_yy -> x^{-3/2} d_eta^2 g, and d_x(x^{-1/2} g) -> x^{-3/2}(d_tau g - (eta/2) d_eta g - g/2). Together these give L g.
- Biot-Savart for an envelope that varies slowly in x, at wavenumber k Omega: psi_hat = (2 k Omega)^{-1} int e^{-k Omega|y-y'|} zeta_hat dy', so v2 = (i/2) e^{-ik Omega x} int e^{-k Omega|y-y'|} env dy'. In eta this is sqrt(nu) K_kt g. Hence x^{3/2} v2 d_y omega_app e^{ik Omega x} = i beta phi2 K_kt g, with beta = a/(2 sqrt nu) = 4.94.
- Identity: gamma = 2 beta kt, i.e. drift and base-vorticity terms have the same large-kt structure.
Dropped terms, all relative O(d(x)) <= 0.197 (100/x)^{1/2} [E]:
- division by 1 + w1 (in the diffusion and in d_x envelope),
- w2 d_y,
- v1 d_x omega_app (size ~ d/2),
- the lateral/upstream arc of r = R, where there is no wake and the plain Oseen-e1 operator applies,
- **coupling to the unsteady wake harmonics omega_app,j** (it maps k -> k +- j, and has size ~ e^{-nu j^2 Omega^2 x}, which is 0.56 for j = 1 at x = 100). **This last one is NOT small [E] and is [open]** (section 6).

## 2. Hermite facts [P]
With t = eta/sqrt2: phi_n = 2^{-n/2} He_n(t) e^{-t^2/2}, and ||phi_n||^2_{L^2(w)} = 2^{1-n} sqrt(pi) n!, where w = e^{eta^2/4}.
L phi_n = -(n/2) phi_n, and <phi_m, phi_n>_w = 0 for m != n.
The functional <g> = int g d eta = <g, phi0>_w has norm ||phi0||_w = (2 sqrt pi)^{1/2} = 1.883.
<phi_n> = 0 for n >= 1, so B_0 g := <g> phi2 satisfies B_0 phi_n = 0 for n >= 1 and B_0 phi0 = 2 sqrt(pi) phi2. Hence **B_0^2 = 0** and the operator is triangular.
Exact propagator of L - c e^tau + i beta B_0 (with drift off): the mode-0 coefficient decays as exp(-c(x - x0)), and the mode-2 coefficient receives
 i beta 2 sqrt(pi) int_{tau0}^{tau} e^{-(tau-s) - c(e^tau - e^s)} c0(s) ds.
In orthonormal coefficients this is bounded by 2.50 beta sup_s int e^{-(1 + c x)(tau - s)} ds <= 2.50 beta/(1 + c R) = 7.8 at R = 100, k = 1. This is an **[P] explicit (pessimistic) bound on the transient**. The float value is much smaller (max ||S|| <= 1.00) because mode 0 is itself damped at rate c x.
Energy: Re<(L - c e^tau - i gamma phi0)g, g>_w <= -c e^tau ||P0 g||^2 - (1/2 + c e^tau) ||(1 - P0) g||^2 [P]. The drift drops out exactly. A naive energy bound on B fails: |Re<B g, g>| <= beta sqrt2 sqrt(pi) ||g||^2 = 12.4 ||g||^2 [P]. **So the base vorticity must be handled through the triangular structure, not by energy.** The float check confirms that, handled that way, it is harmless.

## 3. Why the drift cannot be a perturbation in X_k -> Y [P lower bound; E value]
For the whole-space Oseen-e1 resolvent in flux form, the L^inf -> L^inf norm of F -> grad K_lambda * F equals ||grad K_lambda||_{L^1}. This is exact for convolution operators. The weights W^2 are asymptotically constant over the kernel's range for points far downstream, so the weighted norm is at least that.
The heat-kernel part gives int |d_y K| ~ int 2 (4 pi nu x)^{-1/2} e^{-c x} dx = (nu k Omega)^{-1} = 65/k [E asymptotic].
Hence ||T_R^{-1}|| x ||w_app . grad|| ~ 0.197 x 65/k = 13/k. This is consistent with the phase slip k Omega d L_k = 12.8/k rad. **Neumann in (X_k, Y) with the drift as a perturbation fails for k <~ 13.** It works in the similarity/energy frame only because the drift is skew there.

## 4. Float model check [E] (wxi_model.py)
Setup:
- N = 24 orthonormal Hermite modes of L^2(w), with quadrature on eta in [-22, 22].
- K_kt is applied on the grid.
- The x-march runs from R to R + 8/c, with 160 exponential-midpoint steps in tau.
- Metric: sup_tau int ||S(tau, sigma)||_2 d sigma (the tau-time solution-operator norm) and max ||S||.
Results: the table in section 0.
Not certified:
- float only,
- Galerkin truncation,
- no rigorous tail,
- the metric is a model norm, not exk's.
Possible pitfall: the result depends on c R = 0.585 k^2 (R/100) >~ 1/2. At much smaller R the mode-0 pumping could produce transient growth of up to ~2.5 beta/(1 + cR).

## 5. From the model bound to exk's norms: gaps [open]
(a) Norm mismatch. X_k = sup W^2|zeta| gives only algebraic tails, while L^2(e^{eta^2/4}) demands Gaussian tails. The model bound transfers only on the wake core. It needs a two-region argument:
- Oseen-e1 (exk section 2 kernels) off the wake,
- the similarity frame on |eta| <= eta*,
- a commutator at eta*.
(b) The O(d) remainders of section 1. They are perturbative against the OU gap 1/2 + c x in the energy frame [E, sizes <= 0.2], but no constant is certified.
(c) The harmonic coupling via omega_app,j (j != 0). It is O(0.56) at R = 100 for j = 1. It is a block operator. Its structure is again phi-odd/even Hermite profiles times K, so the same triangular/skew analysis should apply, but it was not done.
(d) The finite-R, near-lateral region, where x ~ R and the boundary-layer ansatz is invalid.
(e) kappa2 and the rigorous U - U_app enclosure (inherited from wkl).
Until (a)-(e) are closed, **b_k' <= 1.06 b_k is [E]**.

## 6. k = 0 [open]
For k = 0 there is no damping (c = 0) and mode 0 is neutral (conserved momentum deficit). The sheet Biot-Savart formula is invalid: v2 comes from continuity, and the nonlocal parts are harmonic. In the kt -> 0 structure, B pumps mode 0 -> mode 2 without any decay of the source. That is exactly the translation/drag-perturbation direction, i.e. the known k = 0 obstruction of exk section 4. It must be removed by bordering F (wkl point 5), with the linearised steady wake then posed on the complement of phi0. On that complement the spectrum is <= -1/2 [P, model]. This is consistent with the "force split" fix but not carried out here.

## 7. MORNING_RUNS
None proposed. A certified Hermite-Galerkin enclosure is a small, well-posed 1-D computation. It would not by itself close a named NK gap, because (a)-(e) remain. So by the standing rule it is not proposed.

Files: wxi_INVERSE.md (this file), wxi_model.py (float check; its last edit restricts the loop to R = 400, k = 1).
