# xquad_SPEC: rigorous kernel quadrature for S_k, K_k on r = R (k = 1..3)

Item: layer-quad-enclosure (prefix xquad). This is mathematics plus one seconds-long check, `xquad_check.py` (about 10 s). No existing .py file was modified. No MORNING_RUNS entry is proposed.
It builds on xrow_SPEC §3.3 and wrow_ROWS §5, and uses the notation of xrow §0.

Parameters: R = 100, Om = 0.38249, lam = 1/(2nu), beta = lam R, mu_k = sqrt(lam^2 + 2i lam k Om), z = mu_k R, and q_k := Im mu_k <= k Om.
- The task text says nu = 1/50, which gives beta = 2500. xrow's numbers (e^{2 beta} = 10^{1086}) use nu = 2/Re = 0.04, which gives beta = 1250.
- Both cases are tabulated. Every theorem below holds for general parameters.

## 0. Main finding: the global Kress split cannot be used at this beta. This corrects xrow §3.3.
On the circle, write s = t' - t and w = 2 z sin(s/2). Then
  kS(t,t') = (R/2 pi nu) e^{beta(cos t - cos t')} K_0(w),
  kK(t,t') = (1/2 pi) e^{beta(cos t - cos t')} [ -beta cos t' K_0(w) - (w/2) K_1(w) ].
The derivation of kK: nu d_{r_y} G_k with d_{r_y}|x-y| = sin(s/2) = |x-y|/(2R), times ds = R dt', using lam R = beta.

**Lemma 0.** Any split kS = a(s) ln(4 sin^2(s/2)) + b(s) with a and b analytic on the real line forces
  a = -(R/4 pi nu) e^{beta(c-c')} I_0(w)   identically.
Proof: the difference of two such a's multiplies a log singularity and must be analytic, so it vanishes near s = 0 and hence everywhere.

On the real axis, |a| reaches about e^{beta(c-c') + 2 Re z |sin(s/2)|}, which is up to e^{4 beta} (about 10^{2171} at beta = 1250).
- The global periodic Kress rule therefore needs about 4 beta/sigma nodes.
- It also needs about 2200-digit arithmetic, because a·ln and b cancel to O(1).
- A C-infinity partition of unity destroys analyticity. It gives no strip and therefore no exponential error theorem with explicit constants.

The fix is a local singular rule on |s| <= delta = 1/|z|, plus Gauss–Legendre panels on [delta, 2 pi - delta].
- On the near zone the log coefficients are O(1).
- On the far zone the kernel has no log split at all, and K_0 decays so that it absorbs e^{beta(c-c')}.
- Everything stays in double-precision range, with values of magnitude at most about R/(2 pi nu) ≈ 400–800.

## 1. Quadrature error theorems (proved here, not cited)
E_rho denotes the Bernstein ellipse with foci ±1 and semi-axis sum rho > 1.

**Lemma 1 (Chebyshev coefficients).** Let f be analytic inside E_rho with |f| <= M there. Then |a_j| <= 2 M rho^{-j}, and
  inf_{p in P_m} ||f - p||_{inf,[-1,1]} <= 2 M rho^{-m}/(rho - 1).
Proof:
- Set u = (zeta + 1/zeta)/2. Then a_j = (1/(pi i)) ∮_{|zeta|=r} f(u(zeta)) zeta^{-j-1} dzeta for every r < rho, so |a_j| <= 2M r^{-j}. Let r -> rho.
- Truncate the Chebyshev series after degree m. The tail is at most Σ_{j>m} 2M rho^{-j} = 2M rho^{-m}/(rho - 1).

**Theorem 1 (positive-weight Gauss rule, explicit).** Let omega >= 0 on [-1,1] with W = ∫omega. Let Q_n be the n-point Gauss rule for omega: its weights are positive, sum to W, and the rule is exact on P_{2n-1}. For f as in Lemma 1,
  |∫ omega f - Q_n f| <= 2W · 2M rho^{1-2n}/(rho - 1).
Proof: for p in P_{2n-1}, |I(f) - Q(f)| = |I(f - p) - Q(f - p)| <= 2W ||f - p||_inf. Apply Lemma 1 with m = 2n - 1.
- Case omega = 1 (Gauss–Legendre, W = 2): the bound is 8 M rho^{1-2n}/(rho - 1).
- Case omega = -ln|u| on [-1,1] (W = 2, and omega >= 0 there): the bound is the same, 8 M rho^{1-2n}/(rho - 1).
- A mapped interval of half-length h/2 multiplies the bound by h/2.
- Alternative without log-Gauss nodes: use the Chebyshev-interpolant product rule with log moments in closed form. By ATAP Thm 8.2 the interpolation error is at most 4M rho^{-n}/(rho - 1), which gives the bound 8 M rho^{-n}/(rho - 1).

**Theorem 2 (periodic trapezoid, for reference).** Let f be 2pi-periodic and analytic with |f| <= M on |Im| <= sigma. Then |f_hat_m| <= M e^{-sigma|m|}, by shifting the contour. The N-point rule has error at most 2·2pi M/(e^{sigma N} - 1).
- The log-product version (Kress): the kernel ln 4sin^2(s/2) has Fourier coefficients -1/|m|. Summing the aliased and tail coefficients gives
  |err| <= 2 pi M e^{-sigma N}(4/sigma + 6/N)/(1 - e^{-2 sigma N})
  with 2N nodes and sigma <= 1.
- It is **not** used here, because of Lemma 0.

## 2. Pointwise bounds on complex s (proved)
**Lemma 2.**
(a) For Re w > 0: |K_nu(w)| <= K_nu(Re w), for nu = 0, 1. This follows from K_nu(w) = ∫_0^inf e^{-w cosh u} cosh(nu u) du.
(b) For x > 0:
    K_0(x) <= sqrt(pi/2x) e^{-x},
    K_1(x) <= sqrt(pi/2x) e^{-x} (1 + 3/(8x)).
  Proof: take the integral representation K_nu(x) = sqrt(pi/2x) e^{-x} Γ(nu+1/2)^{-1} ∫ e^{-t} t^{nu-1/2} (1 + t/2x)^{nu-1/2} dt.
  - For nu = 0, the factor (1 + t/2x)^{-1/2} is at most 1.
  - For nu = 1, use sqrt(1 + a) <= 1 + a/2 and Γ(5/2)/Γ(3/2) = 3/2.
(c) With F(w) := K_0(w) + I_0(w) ln(w/2) and G_1(w) := w K_1(w) - 1 - w I_1(w) ln(w/2):
    |F(w)| <= γ I_0(|w|) + (|w|/2) I_1(|w|),
    |G_1(w)| <= (γ + 1/2)|w| I_1(|w|) + (|w|^2/2) I_0(|w|),
    |I_nu(w)| <= I_nu(|w|).
  These follow from the power series with H_j <= j and Σ j x^{2j}/(j!)^2 = x I_1(2x).

**Lemma 3 (the far-zone exponent).** Let s = x + iy with x in (0, 2pi) and |y| <= y0. Then
  beta Re(cos t - cos(t+s)) - Re w <= E*(y0) := beta (cosh y0 - 1) + 2 R k Om sinh(y0/2).
Proof:
- Write Re w = 2[Re z sin(x/2) cosh(y/2) - Im z cos(x/2) sinh(y/2)] >= 2 beta sin(x/2) - 2 R q_k sinh(|y|/2). This uses Re mu >= lam and cosh >= 1.
- Write Re(cos t - cos(t+s)) = (cos t - cos(t+x)) - cos(t+x)(cosh y - 1).
- The real-axis part is 2 beta sin(x/2)(sin(t + x/2) - 1) <= 0.
Consequently, whenever Re w > 0:
  |kS| <= (R/2 pi nu) sqrt(pi/(2 Re w)) e^{E*},
  |kK| <= (e^{E*}/2 pi) sqrt(pi/(2 Re w)) [ beta cosh y0 + (|w|/2)(1 + 3/(8 Re w)) ].
The panel's lower bound for Re w is w_min = 2 beta min sin(x/2) - 2 R q_k sinh(y0/2), with the minimum taken over the ellipse's real extent.

The near zone uses s = delta u, with u in [-1,1] and delta = 1/|z|. The log term is
  ln(w/2) = ln|u| + L(s),   L = -ln 2 + i arg z + ln(sin(s/2)/(s/2)).
L is analytic, and |ln(sin(s/2)/(s/2))| <= b/(1 - b) with b = 1.1|s|^2/24.

This gives
  kS = A_S(u)(-ln|u|) + B_S(u),   A_S = (R/2 pi nu) e^{beta(c-c')} I_0(w),   B_S = (R/2 pi nu) e^{beta(c-c')} [F - I_0 L],
and, for kK, collecting the -beta c' K_0 and -(1/2)(1 + w I_1 ln(w/2) + G_1) terms:
  A_K = (1/2 pi) e^{..} [beta c' I_0 - (w/2) I_1],   B_K = (1/2 pi) e^{..} [-beta c'(F - I_0 L) - (1/2)(1 + G_1 + w I_1 L)].

On E_e scaled to [-delta, delta]:
- |s| <= delta cosh 1 and |Im s| <= delta sinh 1;
- |w| <= 2|z| sinh(|s|/2) <= 1.56;
- |e^{beta(c-c')}| <= e^{2 beta cosh(Im s/2) sinh(|s|/2)} <= e^{1.56}.
So every coefficient is O(R/nu) with no cancellation.

## 3. The enclosure theorem
**Theorem 3.** Fix k, a target t, and a density rho(t') = Σ_{|m|<=N_m} c_m e^{i m t'}. Use:
- the near zone |s| <= delta = 1/|z|: an n_N-point Gauss–Legendre rule for B·rho, and an n_N-point log-Gauss rule (weight -ln|u|) for A·rho;
- the far zone [delta, 2pi - delta]: geometric panels [a, 2a] from delta at both ends, then uniform panels of length h_u = sigma/sinh 1, each with an n_p-point Gauss–Legendre rule.
Then
  |(S_k rho)(t) - Q_S rho| <= Σ_c |c_m| · eps_S,   and the same for K_k,
with
  eps = 2 delta · 8 M_N e^{1-2n_N}/(e-1) + Σ_panels (h_p/2) · 8 M_p e^{1-2n_p}/(e-1),
where:
- M_N = max(A, B bounds of §2) · e^{N_m delta sinh 1};
- M_p = (Lemma 3 bound with y0 = (h_p/2) sinh 1 and the panel's w_min) · e^{N_m y0}.
Here rho = e is used on every panel. Every constant is explicit. The only inputs are the elementary Bessel bounds of Lemma 2, evaluated at real arguments, where they can be enclosed rigorously.

Proof: combine Theorem 1, Lemma 2 and Lemma 3, and use |e^{i m s}| <= e^{|m||Im s|}.
- Each panel's Bernstein ellipse satisfies Re w >= w_min > 0. This is checked, and holds because 0.729 beta >> 0.588 R q_k.
- So K_0 and K_1 are analytic there, and so is (sin(s/2))-based w. On (0, 2pi) there is no sign issue, since sin(s/2) > 0.

**Numbers** (`xquad_check.py`; floating-point evaluation of the explicit formulas; tolerance 1e-16 per target, and N_m = 16 for Nt = 32):

| nu | k | beta | sigma | E*(sigma) | M_near | n_N | panels | max n_p | nodes/target | eps bound |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.04 | 1 | 1250 | 0.113 (= 4/sqrt beta) | 12.3 | 5.6e3 | 21 | 78 | 25 | 1944 | 1.0e-16 |
| 0.04 | 2 | 1250 | 0.113 | 16.7 | 5.7e3 | 21 | 78 | 26 | 2022 | 9.4e-17 |
| 0.04 | 3 | 1250 | 0.113 | 21.0 | 5.8e3 | 21 | 78 | 27 | 2090 | 9.6e-17 |
| 0.02 | 1 | 2500 | 0.080 | 11.1 | 1.1e4 | 21 | 106 | 25 | 2582 | 1.2e-16 |
| 0.02 | 2 | 2500 | 0.080 | 14.1 | 1.1e4 | 21 | 106 | 26 | 2664 | 1.1e-16 |
| 0.02 | 3 | 2500 | 0.080 | 17.2 | 1.1e4 | 21 | 106 | 27 | 2752 | 9.8e-17 |

- The node count is insensitive to sigma, because n grows only like E*/2. With sigma ≈ 18/sqrt(beta) (E* ≈ 200) the count drops to 1100–1500 nodes per target.
- The moderate sigma = 4/sqrt(beta) is recommended, which settles the xrow question: sigma ~ beta^{-1/2} with M ~ e^{c^2/2 + 1.08 k c} is confirmed, and xrow's "M ~ e^{1/2}" is the c = 1, k -> 0 limit. The wake map is **not** needed for the inner quadrature.
- Checks, all passed:
  - Lemma 2(a–c) at 400 real and 12 complex points;
  - the Lemma 3 bound against the true |kS| (mpmath) at 5400 random complex points, for both nu, k = 1..3 and sigma = (0.5, 1, 2)/sqrt(beta). The largest value of log(true/bound) was <= 0 (strictly below; the printed maximum is the initial value 0).

## 4. From entry errors to delta_B (wrow §5)
Work on the collocation space T_N, with N_t nodes and the normalised discrete L2 norm, which equals the continuous L2 norm on T_N.
1. **Entry error.** For the quadrature matrices S_h and K_h (targets t_j, basis e^{imt'}), let e_S := max_{j,m} |S_h - S_c|_{jm}, where S_c is the exact-integral collocation matrix; define e_K the same way. Theorem 3 gives e_S, e_K <= eps (per unit coefficient). So ||S_h - S_c||_2 <= N_t e_S, and likewise for K.
2. **Rounding.** Add γ_n Σ_i |w_i f_i| (Higham; d5fast's gamma_k) plus the enclosure radius of each Bessel evaluation. This requires ball arithmetic (arb/python-flint) for I_0, I_1, K_0, K_1. Since Σ|w_i f_i| <= ∫|kernel| + eps = O(1), this is about n·1e-16.
3. **Neumann step.** Let N_c = S_c^{-1}(K_c - I/2) and N_h = S_h^{-1}(K_h - I/2). With s_inv := ||S_h^{-1}||_2 (computed, and enclosed by an interval SVD), and if s_inv N_t e_S < 1:
     delta_quad := ||N_h - N_c|| <= s_inv N_t (e_K + e_S ||N_h||) / (1 - s_inv N_t e_S).
   The symbols give ||S^{-1}|| ≈ 2 and ||N|| ≈ 0.5–1 on T_32 [ESTIMATE]. With N_t = 32 and eps ≈ 1e-16 plus rounding of about 1e-14, **delta_quad ≲ 1e-12**. This is negligible in Delta_H1 -> Delta_H1 + delta_B + delta_B^2/(eta' nu).
4. **Truncation term (not a quadrature matter).** delta_B = delta_quad + delta_trunc, where delta_trunc := sup_{omega in T_N} ||N_c omega - N omega||/||omega||.
   - Collocation identity: S_c(q_h - I_N q) = I_N S (I - I_N) q, with q = N omega.
   - So delta_trunc <= ||S_c^{-1}|| · ||I_N S(I - I_N)|| · sup ||(I - I_N) N omega||/||omega||.
   - This needs a strip bound for the exact flux N omega of a trigonometric datum. That flux is analytic in theta, since q = (nu/R) C[y_n] omega - c omega/2. [OPEN, see §6]

## 5. Verified / proved / estimated
- PROVED:
  - Lemma 0 (the global Kress split is infeasible at beta ~ 10^3);
  - Lemma 1 and Theorem 1 (explicit Gauss and log-Gauss constants);
  - Theorem 2;
  - Lemmas 2 and 3 (the far-zone kernel bound e^{E*} with E* = beta(cosh y - 1) + 2RkOm sinh(y/2));
  - Theorem 3 (the enclosure with explicit sigma, M and n);
  - the §4 Neumann formula for delta_quad.
- VERIFIED (floating point, seconds):
  - the Bessel inequalities at sample points;
  - Lemma 3 at 5400 complex points (never violated);
  - the design table.
- ESTIMATED:
  - ||S_h^{-1}|| ≈ 2 and ||N|| ≈ 1, and hence delta_quad ≲ 1e-12. These must be replaced by interval values of the built matrices.
- CITED:
  - only ATAP Thm 8.2, for the optional product-rule variant.
  - Olver and Kress are no longer needed.

## 6. What remains
1. Implement Theorem 3 in ball arithmetic.
   - The log-Gauss nodes and weights must be enclosed (Golub–Welsch plus verification), or the Chebyshev product rule with closed-form log moments used instead.
   - Evaluate the M bounds of §2 in intervals. They are finitely many real Bessel values per panel.
2. **Wake-mapped density.** If the density is trigonometric in phi rather than theta, the factor e^{N_m y0} becomes e^{N_m y0 Λ}, with Λ = sup over the strip of |dphi/dtheta|. This needs the complex extension of omann's map, which is not yet derived. Alternatively, apply the quadrature to the theta-interpolant.
3. delta_trunc (§4.4). This needs a strip or Fourier-tail bound for N omega, omega in T_N.
4. k = 0 is not covered: mu_0 = lam gives Re w = beta-scale and Lemma 3 still holds, but the xrow k = 0, |m| <= 1 issues remain.
