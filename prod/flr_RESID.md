# flr_RESID — building the flux F for the NK residual in Y = {g = div F : sup W^2|F| < inf} (item "flux-residual")

Legend: [P] proved here, [C] standard/cited, [E] estimate, [N] tiny numerical check (seconds).
Y is a QUOTIENT norm: ||g||_Y = inf{ sup W^2|F| : div F = g }. So "the natural flux" (-nu grad w + u w - ikOm grad psi) is
NOT the right F: it is O(1) while its divergence is small. F must be built by inverting div on the small residual g.

## 1. Reading omann.py / orbit.py / steadyom.py (code read only; nothing modified)
Coordinates are xi = ln r and th = phi - a sin phi, with a = 0.9 on the saved orbit. The map is conformal, so div V = r^-2 [d_xi(r V_r) + d_th(r V_th)].
Interior vorticity row k (orbit.resid), multiplied by r^2:
  nu[D2xi + D2thw] w_k - sum_j J++(psi_j, w_{k-j}) - ikOm r^2 w_k,  where J++(p,w) = D_th p D_xi w - D_xi p D_th w.
Here D_xi is centered 2h, and D_th = (f_{j+1}-f_{j-1})/(2 dphi g'_j).
- **Viscous term: conservative [P].** D2xi is the difference of the face fluxes Phi^xi_{i+1/2} = nu(w_{i+1}-w_i)/h. D2thw = (1/(g'_j dphi))(Phi^th_{j+1/2}-Phi^th_{j-1/2}), where Phi^th_{j+1/2} = nu(w_{j+1}-w_j)/(g'_{j+1/2} dphi). The sum over cells with weights h g'_j dphi telescopes. The physical flux is F = Phi/r.
- **div_h u = 0: yes, exactly at every interior node 1 <= i <= Nr-2 [P].** Write u_r = D_th psi/r and u_th = -D_xi psi/r. Then r^2 div_h u = D_xi D_th psi - D_th D_xi psi = 0, because D_xi acts on i with constant coefficients, D_th acts on j with j-only coefficients, and both are centered at those nodes. The one-sided rows at i = 0 and i = Nr-1 do not enter. [N] On the orbit, max|div_h u| is 3e-13 (k=0) and 1e-16..2e-14 (k=1..3).
- **Convection: NOT conservative [P].** J++ is Arakawa's advective Jacobian. With div_h u = 0 it still differs from the flux form J+x(p,w) = D_xi(w D_th p) - D_th(w D_xi p), because the centered product rule fails:
    J++ - J+x = -R_xi(w, D_th p) + R_th(w, D_xi p),   R(f,g)_i = (df_+ dg_+ - df_- dg_-)/(2 dx),  df_+- = f_{i+-1} - f_i.
  The term w(D_xi D_th - D_th D_xi)p = 0 drops out. J+x is conservative with the face flux (Q_i+Q_{i+1})/2 (Q = w r u_r) and the metric weight g'_j. The cell sums of the discrete convection are conservative only up to the commutator.
  [N] Advection by psi_0, taken over interior nodes i = 2..Nr-3 in (xi,th) units:
  | quantity | k=0 | k=1 | k=2 | k=3 |
  |---|---|---|---|---|
  | max abs J++ | 25 | 155 | 12.8 | 1.0 |
  | max abs commutator | 18.6 | 9.0 | 1.1 | 0.28 |
  The k=0 commutator is O(1) relative to J++. This means that at 64x32 with a = 0.9 the grid-scale truncation near the body is O(1). It is an [E] indicator that the continuous residual will NOT be small there.

## 2. Construction of F (per harmonic k, all explicit)
**Step 0: interpolant.** Use trigonometric interpolation in phi (C^inf, periodic) and a C^2 cubic spline in xi for both psi~_k and w~_k on 1 <= r <= R.
- Set u~_k := grad^perp psi~_k exactly. Then div u~ = 0 in the continuum, and the Leibniz issue of section 1 disappears in the continuum.
- The link defect e_k = w~_k + Lap psi~_k is NOT a Y-residual. It belongs to the psi/u link component, wc_NORMS section 4.
- Continuous residual, with u' = u - e1 (omann linearizes about e1 with lam = 1/(2nu)):
    g_k = ikOm w~_k - nu Lap w~_k + e1.grad w~_k + sum_j div(u~'_j w~_{k-j})   in L^inf(1<r<R).
  Because the interpolant is C^1 in both directions, there are no interior surface layers.

**Step 1: tail r > R.** Extend by the exact exterior Oseen solution at lam_e = ikOm whose Dirichlet data equals w~_k(R) and psi~_k(R). This is the solution the DtN rows (Lam, s_src, q2, j2) approximate.
- Then the linear part is exact in r > R, and g_k^tail = div F^tail with F^tail_k = sum_j u~'_j w~_{k-j}. This is already a flux; no inversion is needed. [P, given the extension]
- w~ is continuous at r = R, so the only interface term is a surface layer nu[d_r w~](th) delta_{r=R}. Step 2 absorbs it through a point mass on each ray. psi~ is continuous, so u_r is continuous and div u = 0 holds distributionally. A jump [u_th] is a vortex sheet, and it goes to the link component, not to Y.
- Size of the tail [E]: the terms with k != 0 or j != 0 are exponentially small (GALDI_B). The (0,0) term is W^2|u'_0 w_0| ~ x * x^-1/2 * x^-1 = O(R^-1/2) in the wake, and exponentially small off the wake. **It does not go to 0 faster than R^-1/2, so at R = 100 it is only ~0.1 x C_wake: not small.** This is a real bottleneck. It matches wc_NORMS section 3(iii).

**Step 2: inverting div on g in A = {1 <= r <= R} (ray construction) [P].**
- Ray masses: m_k(th) = int_1^R g_k(rho,th) rho drho, including the r = R layer R nu[d_r w~].
- Mean: M_k = (1/2pi) int m_k dth.
- (a) Angular redistribution in 1 <= r <= 2: take chi = (2/3) 1_{[1,2]}, so that int chi rho drho = 1. Set
    F_th = r chi(r) int_0^th (m_k - M_k) dth'.
  This field is periodic and supported in 1 <= r <= 2. It gives every ray the same mass M_k. The bound is |F_th| <= 2 chi pi max|m_k - M_k|, and W^2 <= 3*5 = 15 on r <= 2, so
    sup W^2|F_th| <= 20 pi max_th|m_k - M_k|.
- (b) Radial transport inward: with g' = g - div(F_th e_th), set
    F_r(r,th) = -(1/r) int_r^R g'(rho,th) rho drho.
  Then F_r = 0 for r >= R, and div F_r e_r = g'.
  **Weight lemma [P]:** along a ray, f(r) = W^2/r = 1/r + a r + (1+a), with a = 1 - cos th. f is convex, and f(1) = 2 + 2a <= 2 f(rho) for all rho >= 1. Hence W(r)^2/r <= 2 W(rho)^2/rho for 1 <= r <= rho, and
    sup W^2|F_r| <= 2 N_ray(g'),  N_ray(g) := sup_th int_1^R W(rho,th)^2 |g(rho,th)| drho (point masses counted with their weight).
  The cost of residual mass at x is therefore ~ W(x)^2 |g| per unit length along the ray. In the wake this is ~ r|g|; upstream it is ~ 2r^2|g|.
- (c) The body flux F_r(1,th) = -M_k remains. **Compatibility:** F.n|_body = 0 holds iff M_k = 0, that is, int_A g_k + int_{r=R} layer = 0.
  - Sending M_k to infinity instead is not possible: F_r = M_k/r gives W^2|F| ~ (1+s) M_k, which is unbounded upstream.
  - For the exact solution, int_Omega w_k = 0 for k >= 1 (zero circulation, u_k = O(r^-2)), and nu closed-integral d_n w = -closed-integral d_tau p = 0. So M_k is a linear functional of the defect: it is residual-sized but not zero.
  - **k=0:** M_0 = (1/2pi)[ -nu closed-integral_{r=1} d_n w~_0 + (flux through r = R) ]. The term nu closed-integral d_n w_0 equals the discrete analogue of zero only up to the Woods-row residual.
  - Two options, and a decision is needed:
    (i) Define Y with free body flux, so the data are (div F, F.n|body). The body flux is then a Neumann datum nu d_n w that the linear operator must accept. This fits the FD structure, where the Woods row is the w-boundary row, and its residual is the body flux.
    (ii) Keep F.n = 0 and subtract M_k by a correction of the orbit's circulation. For k >= 1 this is a one-dimensional compatibility unknown.
    **Recommendation: (i).** The Oseen inverse bounds (wc_NORMS O1/O0) must then take a body-flux datum; for O1 this is a boundary layer potential with the same exponential kernel.
- Total [P, given g]: ||g_k||_Y <= 2 N_ray(g_k) + (2*20pi + 20pi) max|m_k - M_k| + |M_k| (the last term under option (i)) + sup_{r>R} W^2|F_k^tail|.
  The 2 comes from the weight lemma. The 20pi is the angular piece plus its re-routing: div(F_th e_th) has ray mass 0, so N_ray(div F_th e_th) <= 15*(2/3)*2pi max|m-M| ~ 20pi max|m-M|, and 2 times that enters F_r.
- **The time derivative per harmonic:** ikOm w~_k is simply part of g_k and is inverted with everything else. No separate flux is used, because -ikOm grad psi~_k is O(1) and would ruin the quotient. For k >= 1 its ray mass is cancelled by the viscous body flux, which is exactly the compatibility of step 2(c).

## 3. Verified vs estimated
- [P] Viscous term conservative; div_h u = 0 exactly at interior nodes; convection is J++ (not conservative), with an explicit commutator formula; ray/angle inversion with constants 2 and 20pi; weight lemma W^2/r <= 2 W(rho)^2/rho; tail is already in flux form; compatibility condition M_k.
- [C] Exterior Oseen extension exists and the DtN rows approximate it.
- [E] Tail (0,0) is ~ R^-1/2 and not small at R = 100. The O(1) commutator near the body means the 64x32 interpolant residual g near the body is likely O(1), not small, and N_ray weights upstream by 2r^2.
- [N] Only the two few-second checks in section 1 were run.

## 4. MORNING_RUNS
**No entry proposed.** Evaluating N_ray(g_k), m_k and M_k for the spline interpolant is a small computation. But it would not certainly close a gap: the section 1 indicator suggests the answer is "too large at 64x32", and even a verified number does not close the unproven wc_NORMS O0 or the tail rate. There is no referee agreement.

## 5. Remaining
1. Decide option (i) vs (ii) for the body flux / M_k, and extend O1/O0 to a body-flux datum.
2. The tail (0,0) term is O(R^-1/2). A far-field ansatz better than e1-Oseen is needed, for example subtracting the explicit nonlinear wake w_0 u'_0 asymptotics, or the NK b must absorb it.
3. Resolution near the body: the J++ commutator is O(1) at 64x32 with a = 0.9, so a finer or residual-corrected orbit is needed before a small Y residual is plausible.
