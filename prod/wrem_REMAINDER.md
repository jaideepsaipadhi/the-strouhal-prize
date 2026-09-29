# wrem_REMAINDER — explicit remainder bound for u~_0 on r >= R (item wake-decay-remainder)

This builds on wdec_U0.md (Lemma W1: Ŵ|E e_j| <= 2.353 on |x| >= 1).
Parameters: nu = 0.04, k = 1/(2nu) = 12.5, and R = 100 for the numbers.
Scope: this is the LINEAR Oseen exterior model (omann DtN) on r > R. (u,p) = time-mean (u~_0, p_0), with p normalised so that p(inf) = 0.

Tags:
- [P] = proved here by hand.
- [P-DLMF] = rests on a cited classical Bessel bound.
- [N] = the value of a closed-form formula (python one-liner, < 1 s).

Boundary data on r = R:
- U = sup|u|, G = sup|grad u|_op, P = sup|p|, and L_p = sup|d_theta p|.
- ||u||_1 = the L1 norm of u on r = R, and ||sigma||_1 = the L1 norm of sigma on r = R.
- sigma = T(u,p)n - (e1.n)u, with T = nu(grad u + grad u^T) - pI.
- Then ||sigma||_1 <= 2 pi R (2 nu G + P + U), and |f| = |∮sigma| <= ||sigma||_1.

## 0. Kernel facts [P]
- g := (A + log r)/(2pi), where A = e^{k z1} K0(k|z|).
- The columns of E are E e1 = G_O e1 - grad g and E e2 = grad^perp g, with G_O = (k/pi)A. I re-derived this from E = delta G_O - dd Psi, using d1 Psi = g.
- The Oseen pressure is P_j = z_j/(2 pi |z|^2), because Delta P = div delta.

Let phi be the angle between z and e1, s = |z| - z1 = |z|(1 - cos phi), and zhat = z/|z|. The Hessian and gradient are exact [P]:
- Hess g = (k^2/2pi) e^{kz1} N + (k/2pi) e^{kz1} K1 (2 zhat zhat - I)/|z| + (I - 2 zhat zhat)/(2 pi |z|^2)
- N = K0(e1e1 + zhat zhat) - K1(zhat e1^T + e1 zhat^T) = K0 (e1 - zhat)(e1 - zhat)^T + (K0 - K1)(zhat e1^T + e1 zhat^T)
- grad(E e1) = (k^2/2pi) e^{kz1} M + (same K1 and log terms)
- M = K0(e1e1 - zhat zhat) + K1(zhat e1^T - e1 zhat^T), so |M|_op <= |sin phi|(K0 + K1)

This is the matrix form of the k0-grad-inverse-N57 identity |K0 e1 - K1 zhat|^2 = (K1 - K0)^2 + 2K0K1(1 - cos phi).

The Bessel bounds use t = k|z| and g_t = e^t sqrt(2t/pi):
- g_t K0 <= 1 and g_t K1 <= 1 + 1/(2t). These are already in W1.
- g_t (K1 - K0) <= 1/(2t) [P-DLMF]. DLMF 10.40(ii) states that the Hankel remainder is bounded by the first neglected term and has the same sign when l >= nu - 1/2. So g_t K1 <= 1 + 3/(8t) and g_t K0 >= 1 - 1/(8t).

The following hold for all s >= 0 [P]:
- |sin phi| <= sqrt(2s/|z|)
- sqrt(s) e^{-ks} <= (2ek)^{-1/2}
- s e^{-ks} <= (ek)^{-1}

**Lemma G (gradient).** Take |z| >= rho, and set a1 = (k/2pi) sqrt(pi/(2e)) (2 + 1/(2k rho)) and a2 = sqrt(k/(8pi)) (2/e + 2 + 1/(2k rho)). Then for j = 1, 2 [P]:

  |grad(E e_j)(z)|_op <= a1/|z| + a2/|z|^{3/2} + 1/(2 pi |z|^2).

The wake gain is the sin phi (or (e1 - zhat)^2) factor. Against e^{-ks}, it turns the naive k^{1/2}|z|^{-1/2} into k/|z|.

**Lemma E (shifted weight).** Let |y| = R and |z| = |x - y| >= R/2. Then Ŵ(x) <= sqrt(2(1+|x|)) <= sqrt(2(3 + 2/R)|z|), and [P]:

  Ŵ(x) |E(z) e_j| <= B_E := sqrt(2(3+2/R)) [ sqrt(k/8pi)(2 + 1/(kR)) + 1/(2 pi sqrt(R/2)) ],
  Ŵ(x) |K_j(z)| <= B_D := B_E + sqrt(2(3+2/R)|z|) [ 2nu(a1/|z| + a2/|z|^{3/2} + 1/(2pi|z|^2)) + 1/(2pi|z|) ], evaluated at |z| = R/2.

Here K_j = T(E e_j, P_j)n + (e1.n) E e_j is the double-layer kernel. The bound uses |T n| <= 2nu|grad|_op + |P|.
Note that 2nu a1 = (1/2pi) sqrt(pi/2e)(2+...) = 0.242: the factor k cancels against nu.

## 1. Green representation on r > R [P, standard; Galdi Ch. VII, exterior Oseen]
For |x| > R:

  u(x) = ∮_{|y|=R} [ E(x-y) sigma(y) - K(x,y) u(y) ] dS_y   (Form A)
       = E(x) f + ∮ [E(x-y) - E(x)] sigma dS - ∮ K u dS,  with f = ∮ sigma   (Form B)

Signs and orientation do not affect the bounds, which use absolute values only. The outer-circle term vanishes because of the Oseen decay.
Converting column sums to Euclidean norms costs a factor sqrt2.

**(A) For |x| >= 3R/2** (so |x - y| >= R/2):

  Ŵ|u(x)| <= sqrt2 (B_E ||sigma||_1 + B_D ||u||_1).

**(B) For |x| >= 2R.** On the segment x - ty we have |x - ty| >= |x|/2 >= R. Lemma G is applied with rho = |x|/2, and W1 is applied to E(x)f:

  Ŵ|u(x)| <= 2.353 F_eff + C_SL(|x|) ||sigma||_1 + sqrt2 B_D ||u||_1,
  C_SL(X) = sqrt2 R sqrt(2(1+X)) [2a1/X + a2 (2/X)^{3/2} + 2/(pi X^2)].

C_SL decreases in X like R k X^{-1/2}.

## 2. Annulus R <= r <= 3R/2: maximum principle [P]
Oseen p is harmonic, and p -> 0 at infinity. Its flux ∮∂_n p is independent of the radius and tends to 0, so there is no log term.

Let h be the holomorphic function on |z| > R with Re h = -p and h(inf) = 0. Set grad phi := (Re h, -Im h). Then phi is locally harmonic and p = -d1 phi.

Put v = u - grad phi. Then div v = 0 and each component satisfies -nu Delta v_i + d1 v_i = 0. Check: -nu Delta u + d1 u + grad p = d1 grad phi - grad d1 phi = 0.

Both v_i and d_i phi tend to 0 at infinity. The weak maximum principle for the scalar Oseen operator (no zero-order term) and for harmonic functions then gives, for all r >= R:

  |u(x)| <= |u1| + |u2| <= 2U + 2(P + H),  where H = sup_{r=R} |Im h| = sup |Hilbert(p)|.

The Hilbert-transform bound on the circle is [P]. It splits the cot kernel at delta = P/L_p and uses t cot(t/2) <= 2 and sin x >= 2x/pi:

  H <= (2/pi) P (1 + log(pi L_p / P))  if P <= pi L_p;  otherwise H <= 2 L_p.

Hence, for R <= r <= r1:

  Ŵ|u| <= sqrt(2(1+r1)) * 2 (U + P + H).

## 3. Final statement [P; numbers N]
With k = 12.5, nu = 0.04 and R = 100:
- a1 = 3.026, a2 = 1.930 (rho = R/2)
- B_E = 3.523, B_D = 3.670
- sqrt2 B_E = 4.982, sqrt2 B_D = 5.191
- C_SL(2R) = 91.3, C_SL(1e3) = 39.4, C_SL(1e4) = 12.2, C_SL(1e5) = 3.84

**Theorem R.** For the linear Oseen exterior (u,p) = (u~_0, p_0) on r > R = 100, with p(inf) = 0, we have sup_{r >= R} Ŵ|u| <= max(I, II), where:
- I := 34.76 (U + P + H). This covers R <= r <= 150, with sqrt(2*151) = 17.38.
- II := min{ 4.982 ||sigma||_1 + 5.191 ||u||_1 , 2.353 F_eff + 91.3 ||sigma||_1 + 5.191 ||u||_1 }. This covers r >= 150; the second option is valid only for r >= 200.

In sup-data form, ||sigma||_1 <= 628.3 (0.08 G + P + U) and ||u||_1 <= 628.3 U. Form A then gives II <= 3130.6 (0.08 G + P + U) + 3261.3 U.

On r >= X the coefficient 91.3 improves to C_SL(X), and it tends to 0 as X -> inf. So limsup Ŵ|u| <= 1.4105 F_eff is recovered.

Honest reading:
- Form B (the "2.353 F_eff + remainder" form) is WORSE than Form A at moderate r, because ||sigma||_1 >= |f| and 91.3 >> 4.98.
- The usable global bound is Form A plus the max principle. Its leading term is <= 4.98 ||sigma||_1 ≈ 2.1 x (2.353 F) when sigma has a nearly single sign (then ||sigma||_1 ≈ |f|) [E].
- The sup-data form is lossy by a factor of about 2 pi R. Use L1 traces.

## Verified vs estimated
- [P]: the representation, Lemmas G and E, the annulus max-principle argument, the Hilbert bound, and all formulas.
- [P-DLMF]: the (K1 - K0) bound. It is cited, not re-proved.
- [N]: the constants, which are closed-form evaluations and exact up to float rounding. Rounding to 3-4 digits was done upward except where noted. A rigorous run needs an interval re-evaluation of eight closed-form numbers, which is trivial.
- [E]: the relation ||sigma||_1 ≈ |f|, and all data values (U, G, P, L_p, H, and the L1 traces from the orbit at R = 100). None of these have been evaluated or certified.

Still open:
- Certified boundary data from a verified orbit.
- The pressure normalisation p(inf) = 0 must be checked against the code's p convention.
- The nonlinear exterior (the Reynolds-stress volume term), as in wdec_U0 §Verdict.
- A sharper annulus bound. The max-principle bound is unweighted, and its sqrt(2(1+r1)) = 17.4 factor is the main loss.
No MORNING_RUNS entry is proposed.
