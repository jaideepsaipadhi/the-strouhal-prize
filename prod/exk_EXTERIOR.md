# exk_EXTERIOR — exterior kernels, D3 tail in (X,Y), boundary Biot-Savart (item "exterior-kernels")

Legend: **[P]** proved here, constant explicit. **[C]** proved modulo a cited standard fact, named. **[E]** estimate/heuristic. **[X]** correction to an earlier doc.
Units: both conventions are given. (A) body r > a = 1/2, nu = 1/Re = 0.02, Omega = 0.76498. (B) code units (omann/spec: radius 1, nu = 2/Re = 0.04, Omega = 0.38249). W = sqrt(1+r) sqrt(1+s), s = r - x1, in either unit.
Checks run: only a few 1-D quadratures (seconds, scipy). No jobs. No MORNING_RUNS entry.

## 0. Summary
1. **[P] W is submultiplicative:** W(x) <= W(y) W(x-y) for all x, y in R^2. This is sharper than Lemma W's (1+L|z|) shift because it is anisotropic. It lowers the k>=1 kernel constant M_k from ~1e12 to 1.8e7 (k=1), 6.0e5 (k=2), 7.7e3 (k=5), 4.5e2 (k=10), in units (A).
2. **[P] Explicit Oseen-resolvent vorticity kernel bound:** |grad K_lambda(z)| <= (alpha + beta/|z|) exp(-(mu_r|z| - z1)/(2nu)), with alpha, beta, mu_r in closed form (section 2).
3. **[X] Lemma O1 is wrong for the velocity:** the velocity kernel E_lambda does NOT decay exponentially. Its tail is ~ 1/(2 pi |lambda| |z|^2) (potential part). W|u| is still bounded, but not by the formula in wc_NORMS. See section 3.
4. **[P] D3 tail redone for W^2 flux data, k>=1:** ||Delta_R||_{X_k -> Y} <= (C_U + C_om)(1+R)^{-1/2}, hence eta_k(R) <= b_k(R)(C_U + C_om)(1+R)^{-1/2}. It needs no gradient of zeta and no kernel. **k=0 fails:** the term w omega_0 gives an R-independent O(C_U), which agrees with the measured D3-q k=0 non-closure.
5. **[P] Boundary Biot-Savart:** zero extension across the no-slip wall is exact. The constants become 4/(pi theta) = 4.92 (unchanged) and 0.871 (units A) / 1.297 (units B) on the omega term. This closes wc_NORMS remaining item 3.
6. **[P]/[open] Correction potentials:** the exact homogeneous exterior solutions Phi_n and their weighted bounds are given. **Finding:** as a basis on the wall they are conditioned like e^{a/nu} = e^{25}, so bounding the no-slip correction through them is useless. Also, in the D3 decomposition the body lies inside the certified FD region, so the NK chain does not need them (section 5).

## 1. Submultiplicative weight [P]
Two facts: s(x) = |x| - x1 is subadditive, since |y+z| <= |y|+|z|, and 1+|y+z| <= (1+|y|)(1+|z|). Hence
  W(y+z)^2 = (1+|y+z|)(1+s(y+z)) <= (1+|y|)(1+|z|)(1+s(y)+s(z)) <= W(y)^2 W(z)^2.
Consequence, for any convolution kernel G:
  sup W^m |G * F| <= [ int |G(z)| W(z)^m dz ] sup W^m |F|.
This holds on all of R^2 and needs no Lipschitz constant.

## 2. Explicit vorticity kernel, k>=1 [P, modulo standard integral representations]
K_lambda(x) = (2 pi nu)^-1 e^{x1/2nu} K0(mu|x|/2nu), with mu = sqrt(1+4 nu lambda), lambda = ik Omega, mu_r = Re mu = sqrt((1+sqrt(1+16nu^2k^2Omega^2))/2) > 1.
- Integral representations (valid for Re z > 0): K0(z) = int_1^inf e^{-zu}(u^2-1)^{-1/2} du and K1(z) = z int_1^inf e^{-zu}(u^2-1)^{1/2} du.
  With a = Re z: |K0(z)| <= K0(a) <= K1(a) <= (1+1/a)e^{-a}, and |K1(z)| <= (|z|/a)(1+1/a)e^{-a}. [P from the representations]
- The gradient is (2 pi nu)^-1 e^{x1/2nu} [ e1 K0(z)/(2nu) - (mu/2nu) K1(z) x/|x| ] with z = mu|x|/2nu. Therefore
  **|grad K_lambda(x)| <= (alpha + beta/|x|) e^{-c|x|} e^{-s(x)/2nu},**
  where alpha = (1+|mu|^2/mu_r)/(4 pi nu^2), beta = 2 nu alpha/mu_r, and c = (mu_r - 1)/(2nu) ~ nu k^2 Omega^2.
  The exponent uses mu_r|x| - x1 = (mu_r-1)|x| + s(x), exactly.
- Weighted constant with m = 2 via section 1, using polar angle integrals in closed form with Bessel I:
  M_k = int_0^inf (alpha t + beta)(1+t) e^{-ct} J(t) dt, where J(t) = 2 pi [ ive0(t/2nu)(1+t) - t ive1(t/2nu) ].
  This gives ||omega_k||_{W^2} <= M_k sup W^2|F| for omega_k = grad K_lambda * F (whole space).

| k | c (A) | alpha (A) | M_k new (A) | M_k old Lemma-W shift (A) | M_k new (B) |
|---|---|---|---|---|---|
| 1 | 0.01169 | 398.2 | 1.85e7 | 3.0e12 | 3.75e7 |
| 2 | 0.0466 | 399.0 | 5.98e5 | 1.2e10 | 1.20e6 |
| 3 | 0.104 | 400.4 | 8.3e4 | 5.0e8 | 1.64e5 |
| 5 | 0.284 | 404.7 | 7.7e3 | 9.6e6 | 1.44e4 |
| 10 | — | — | 4.5e2 | — | 7.2e2 |

Large-t asymptotics: M_k ~ alpha sqrt(4 pi nu) Gamma(5/2) c^{-5/2}. The c^-5/2 improves on c^-4, but k=1,2 remain useless as direct NK constants.
Status: the numbers come from 1-D quadrature (seconds) of an explicit majorant. Making them rigorous needs an interval quadrature, which is a trivial script with a monotone integrand tail. [E as a number, P as a formula]

## 3. [X] Velocity kernel is algebraic, not exponential
Symbol of the velocity for flux data: xi xi^perp / (|xi|^2 m(xi)), with m = lambda + i xi1 + nu|xi|^2. Partial fractions (exact):
  1/(|xi|^2 m) = (1/lambda) [ 1/|xi|^2 - (nu + i xi1/|xi|^2)/m ].
So E_lambda = (1/lambda) grad^perp grad G  -  (nu/lambda) grad^perp grad K_lambda  -  (1/lambda) grad^perp grad (d1 G * K_lambda).
- The first term is a Calderon-Zygmund kernel ~ 1/(2 pi |lambda| |z|^2). It is not exponentially small, and CZ is unbounded on L^inf.
- The locally singular parts cancel between the terms (the full kernel is ~ log|z| at 0), but the tail |z|^-2 remains.
- W|u_k| is still finite by the direct region split, in place of the shift: for x at distance X, |y| < X/2 gives X^{-1} X^{1/2}, |y-x| < X/2 gives X^{-1} log X, and the far region is summable. So W|u_k| <~ sup W^2|F|, and even decays. **The constant is NOT explicit [E]**, and the wc_NORMS claim |grad E_lambda| <= A e^{-c|z|} must be withdrawn.
- A useful exact identity for any exterior solution: (lambda + d1) psi = nu omega + (harmonic) on the region where the source vanishes. The velocity therefore follows from omega by the transport inverse (lambda + d1)^-1, which gives no decay when lambda is purely imaginary. This is where the algebraic tail comes from.

## 4. D3 tail for W^2 flux data [P for k>=1, given cited base-flow bounds]
Divergence form: Delta_R v = div( 1_{r>R} (w zeta + v omega_U) ), with Utilde = e1 + 1_{r<R} w written in flux form. This is exact, including the delta layer at r = R, provided T_R is assembled in flux form with the exact Utilde-DtN.
Base-flow inputs [C, cited, not computed]: |w| <= C_U W^-1 (GALDI_B line 17 / D3), and |omega_U| <= C_om W^-2. The steady Oseen wake vorticity is ~ r^-1 Gaussian and exponentially small off the wake.
- k>=1 (u in W^-1, zeta in W^-2): W^2 |w zeta + v omega_U| <= (|w| + W|omega_U|) ||v||_X. Hence
  **||Delta_R||_{X_k->Y} <= sup_{r>R}(|w| + W|omega_U|) <= (C_U + C_om)(1+R)^{-1/2}**, using W >= sqrt(1+r).
  Then eta_k(R) <= b_k(R) (C_U + C_om)(1+R)^{-1/2}. The rate is exactly R^-1/2, and there is no gradient of zeta and no parabolic regularity (old step (a)). This agrees with measured D3-q2 (R^-0.43 with frozen U).
- k=0 (zeta in W^-1): W^2|w omega_0| <= W|w| ||v|| <= C_U ||v||. **No decay, and sharp in the wake** (w ~ W^-1 there). The v omega_U term is fine (C_om W^-1). So in the pair (X_0, Y) the k=0 tail is NOT small. This agrees with D3-q (k=0 eta did not decay) and confirms that the k=0 fix must be structural: a force split plus an exact steady (psi, omega) DtN, or a weight on omega_0 that gains in the wake.
- Orbit harmonics (Route B linearises about the orbit): the couplings 1_{r>R} div(U_j omega_{k-j} + u_{k-j} Omega_j) obey the Lemma B counts. They decay like (1+R)^{-1/2} exactly when a factor with an X_k (k != 0) weight appears twice. The pairing with omega_0 has the same obstruction as above.
- Caveat (D3-q round 2): the measured tail is dominated by the discrete far-field row, not by Delta_R. The bound above is for the exact-DtN T_R. The discrete row error is a separate, still open, certified term.

## 5. Correction potentials (no-slip) for the exterior problem
Exact homogeneous solutions of (lambda + d1 - nu Delta)Phi = 0 in r > a: Phi_n = e^{x1/2nu} K_n(mu r/2nu) e^{in theta}.
Weighted bound [C: |K_n(z)| <= K_n(Re z) from int_0^inf e^{-z cosh t} cosh(nt) dt; sqrt(t) e^t K_n(t) is nonincreasing for n >= 1/2]:
  sup W^2|Phi_n| <= K_n(a0) e^{a0} sup_{r>=a} (1+r) sqrt(a/r) e^{-cr},  where a0 = mu_r a/2nu,
using (1+s)e^{-s/2nu} <= 1 for 2nu <= 1. This is explicit, and ~ K_n(a0)e^{a0} (2ec)^{-1/2} for small c.
**Obstruction [P]:** on the wall, |Phi_n| varies by a factor e^{a/nu} (= e^{25} in both unit systems) between front and back. The no-slip moment system for the coefficients a_n is therefore conditioned like e^{25}. A correction bound built from Phi_n is hopeless.
**Resolution:** in the D3 decomposition L = T_R + Delta_R, the body and its boundary layer lie inside r < R and are carried by the certified FD inverse b_k(R). Only the exterior r > R, with no wall, needs kernel information, and by section 4 not even that: eta <= b * ||Delta_R||. So for k>=1 **no exterior-with-wall kernel constant is needed in the NK chain.** Lemma O1 is only needed if one wants a continuum (non-FD) inverse, and there the velocity part is open (section 3).

## 6. Boundary constant for Lemma BS [P]
Setup: no-slip gives psi = const and d_n psi = 0 on r = a. Gauge the constant to 0 (for k>=1 it is the osc-norm gauge). Extend psi by 0 into r < a.
- Since the Cauchy data vanish, psi_ext is in W^{2,inf}_loc(R^2) with Delta psi_ext = omega 1_{r>a}: there is no single or double layer.
- Lemma BS therefore applies on ANY disk B(x, theta W(x)), including disks that cut the body, with the same Green representation.
- The weight step needs W(x) <= kappa W(y) for y in B ∩ Omega. Near the body (r_x < a + theta W(x)): W(x)^2 <= (1+r)(1+2r), so W(x) <= W* with W* the root of (1 - 2theta^2)W^2 - theta(3+4a)W - (1+a)(1+2a) = 0. Also W(y) >= sqrt(1+a).
  - (A) a = 1/2: W* = 2.753, kappa = 2.247.
  - (B) a = 1: W* = 3.878, kappa = 2.742.
  Away from the body, kappa = 2 (Lemma W).
- **Constants (A):** W|u(x)| <= (4/(pi theta)) osc_{dB} psi_ext + (2theta/3) kappa^2 ||omega||_{W^2} = **4.92 osc + 0.871 ||omega||_{W^2}**.
- **Constants (B):** **4.92 osc + 1.297 ||omega||_{W^2}**.
- The osc norm must include the wall value 0.
- So C_BS = 4.92 globally, and the near-body case costs nothing in the harmonic term.
- Caveat: for the discrete link (FD psi to X) the same argument needs the FD wall rows to impose psi = d_n psi = 0. That is a property of omann, not checked here.

## 7. What remains (honest)
1. k=0: the (X_0, Y) pair makes Delta_R O(1) (section 4). This is the main obstruction and it is structural. Not attacked further here.
2. An explicit velocity-kernel constant for W|u_k| from W^2 flux (section 3) is only needed for a continuum inverse. [E]
3. C_U and C_om are cited, not computed. They are needed for eta_k(R) as a number.
4. The discrete far-field row error, i.e. the transparency of the exact DtN (D3-q2), is still uncertified.
5. The M_k table as rigorous numbers: an interval quadrature. It is not needed for the NK chain (section 5), so no MORNING entry is proposed.

MORNING_RUNS: **none proposed.** No small computation is certain to close a stated gap: the k>=1 tail is closed by the formula, and the k=0 gap is structural.
