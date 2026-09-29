# th3_ : Theta^3 residual scaling vs Theta^1 + phi-tail (item theta3-residual-scaling)

Assumptions: log-polar xi = ln r; wake map theta = phi - a sin phi with a constant on the region (per MACHINERY §WMAP); Theta := dtheta/dphi = 1 - a cos phi in [1-a, 1+a].
If a = a(xi) varies (an "a_outer" profile), there are extra xi-phi cross terms (theta_xi = -a'(xi) sin phi). They are not treated here. That case is OPEN.

## 1. Mapped equations
d_theta = Theta^-1 d_phi, and d_theta^2 = Theta^-2 d_phi^2 - a sin(phi) Theta^-3 d_phi.
Physical equations: psi_xixi + psi_thth + e^{2xi} omega = 0 and
e^{2xi} omega_t + (psi_th omega_xi - psi_xi omega_th) = nu (omega_xixi + omega_thth).

Theta^3 form (multiply by Theta^3):
 (P3)  Theta^3 psi_xixi + Theta psi_phph - a sin(phi) psi_ph + e^{2xi} Theta^3 omega = 0
 (V3)  e^{2xi} Theta^3 omega_t + Theta^2 (psi_ph omega_xi - psi_xi omega_ph) - nu (Theta^3 omega_xixi + Theta omega_phph - a sin(phi) omega_ph) = 0
Explicit trig polynomials (c = cos phi):
 Theta   = 1 - a c
 Theta^2 = (1 + a^2/2) - 2a c + (a^2/2) cos 2phi
 Theta^3 = (1 + 3a^2/2) - (3a + 3a^3/4) c + (3a^2/2) cos 2phi - (a^3/4) cos 3phi
 a sin phi is exact.
Their l1 (Wiener) norms are (1+a)^p. Their inverses have l1 norms exactly (1-a)^-p, because every Fourier coefficient of (1 - a c)^-p is positive (mtail_).
All metric factors are exact with phi-band <= 3. There is NO metric phi-tail.

Jacobi-Anger enters only through data written in theta: the free stream psi_inf ~ U r sin(theta) and the cylinder and far-field harmonics e^{i m theta}.
 e^{i m theta} = e^{i m phi} e^{-i m a sin phi} = sum_n J_n(m a) e^{i(m-n)phi}.
Remainder: sum_{|n|>N} |J_n(z)| <= 2 (|z|/2)^{N+1}/(N+1)! * e^{|z|/2} <= 2 |z|^{N+1}/(N+1)! for |z| <= 2 ln 2 * ... (the a^n/n! form is a valid, cruder bound for |z| = a < 1).
At m = 1 and n = 25: a^25/25! = 4.6e-27 (a = 0.9) and 3.4e-26 (a = 0.975). These are negligible.

Theta^1 form, for comparison (multiply by Theta):
 Theta psi_xixi + Theta^-1 psi_phph - a sin(phi) Theta^-2 psi_ph + e^{2xi} Theta omega = 0, and the same for the omega row.
In this form the nonlinear term psi_ph omega_xi - psi_xi omega_ph is METRIC-FREE. The terms Theta^-1 and Theta^-2 sin(phi) have infinite phi-tails.
Relative l1 tail <= 1e-10 needs (mtail_, re-evaluated here):
| a | half-bandwidth N* for p = 1, 2, 3 |
|---|---|
| 0.9 | 49, 55, 59 |
| 0.975 | 102, 113, 123 |

## 2. How the rescaling enters the NK bounds
Let G = T F, where T = diag(Theta^3, Theta^3) acts as row multiplication. T is constant (independent of x) and invertible, so G and F have the same zeros.

(a) Affine covariance. DG^-1 G = DF^-1 F and DG^-1 D^2G = DF^-1 D^2F. With exact inverses, the Newton step, Y = ||A G(x)|| and Z are identical for both forms.
The rescaling only changes (i) the truncation and tail errors, and (ii) how the bounds are split into norm products.

(b) Covariant evaluation (recommended). Build A_G as the numerical inverse of the finite Galerkin block of DG. Compute Y = ||A_G G(xbar)|| as a single vector norm. Bound Z0 = ||I - A_G DG|| and Z2 through ||A_G M_{Theta^2}|| as one computed operator (finite part plus tail).
Done this way, ||Theta^-3|| NEVER appears. The only rescaling cost is in the harmonic and phi-tail estimate. That estimate is an energy/numerical-range argument whose natural pairing is L2(Theta dphi); the Theta^3 row form uses L2(Theta^3 dphi). Switching between these equivalent norms costs sup/inf of Theta^2 under a square root, i.e. (1+a)/(1-a) once:
| a | (1+a)/(1-a) |
|---|---|
| 0.9 | 19 |
| 0.975 | 79 |
This is a pointwise sup/inf factor, not a Wiener norm.

(c) Non-covariant splitting (to avoid). If one uses A_G = A_F T^-1, or bounds ||A_G|| <= ||A_F|| ||Theta^-3||, then Y, Z1 and Z2 each pick up ||Theta^-3||_A = (1-a)^-3. If the D^2G factor is also bounded by ||Theta^3||, the loss becomes kappa = ((1+a)/(1-a))^3.
| a | (1-a)^-3 | kappa |
|---|---|---|
| 0.9 | 1.0e3 | 6.9e3 |
| 0.975 | 6.4e4 | 4.9e5 |
The radii condition (1-Z0)^2 > 2 Z2 Y0 then needs Y0 smaller by a factor of about kappa, i.e. below 1e-10 to 1e-12 against the current target of about 5.6e-7. At a = 0.975 this is fatal.

## 3. Decision
- If the bounds are evaluated covariantly (2b), both forms have the same NK constants up to tails.
  - Theta^3 form: zero metric tail and exact band-3 coefficients. Costs: a wider matrix band (m +- 3), a Theta^2 factor on the nonlinearity, and one factor (1+a)/(1-a) (19 or 79) in the analytic harmonic-tail argument.
  - Theta^1 form: metric-free nonlinearity and physical energy pairing (no factor of 19 or 79). Cost: an additive phi-tail error of <= 1e-10 relative at N >= 55 (a = 0.9) or N >= 113 (a = 0.975). This needs the orbit phi-bandwidth M <= N*/2 - 3 for the aliasing term 2T_p(Np/2 - M - d).
  => Theta^1 form + mtail_ table gives the SMALLER total NK bound at both a = 0.9 and a = 0.975. Its tail is additive and ~1e-10, while the Theta^3 form's tail argument costs a multiplicative 19 or 79.
  Use Theta^3 only to evaluate the residual Y (exact, and a covariant vector norm).
- If the bounds are split non-covariantly, Theta^3 loses by 1e3 to 5e5. Never do that.
- The Theta^1 advantage is ESTIMATED: it assumes the phi-bandwidth M of the orbit is within N*/2 - 3, i.e. about 24 at a = 0.9 and about 53 at a = 0.975. The caveat M = 48 is assumed, not proved, and at a = 0.9 that exceeds 24. In that case the tail is not 1e-10 and the choice has to be re-derived (see Remains).

## 4. Status
- Verified (algebra, and a few seconds of arithmetic): §1 equations, the trig expansions, the l1 norms, the N* table, the numeric factors, and the affine-covariance identity.
- Estimated: the choice in §3, which depends on the orbit phi-bandwidth. Constant-a assumption.
- Remains: the variable-a(xi) cross terms; a bound on the orbit phi-bandwidth or tail (the real gap); the (1+a)/(1-a) equivalence inside the blockrec numerical-range argument.
- No MORNING_RUNS entry. No small run is certain to close a gap.
