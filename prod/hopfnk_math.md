# hopfnk_math.md: rescaled Hopf-branch NK formulation (item hopf-rescaled-nk)

Status: mathematics only. I ran no computation and added no MORNING_RUNS entry.
Labels: PROVED means proved here, given the stated hypotheses H1-H4. ESTIMATED means a heuristic or unchecked number.

## 0. Setting
Here F(u,Re) is the Navier-Stokes vector field in the spec_core variables (nu = 2/Re, radius 1). F is quadratic in u and affine in nu:
  F(u,Re) = N0 + nu(Re) A u + B(u,u),
where A is the viscous part and B is the symmetric bilinear convection part. Boundary data sit in the affine part.
U_s(Re) is the steady branch with F(U_s(Re),Re)=0. The linearisation is L(Re) = D_uF(U_s(Re),Re) = nu A + 2B(U_s,.).
Periodic orbits use tau = Omega t, so a solution satisfies Omega d_tau u = F(u,Re) and is 2pi-periodic in tau.
Harmonics: u = sum_k u_k e^{ik tau} with u_{-k} = conj(u_k).

Hypotheses:
- H1 (simple critical eigenvalue). At Re_c, L_c = L(Re_c) has eigenvalues +-i w_c with w_c > 0. Each is algebraically simple, with eigenvector q and adjoint eigenvector q* (L_c* q* = -i w_c q*). Normalise ||q|| = 1 and <q*,q> = 1.
- H2 (nonresonance / gap). For every integer k with k != +-1, the operator A_k = L_c - i k w_c is boundedly invertible Y -> Z, and gamma_off := inf_{k != +-1} 1/||A_k^{-1}||_{Z->Y} > 0. For k = 1, the reduced operator S := (A_1 restricted to {<q*,.>=0} -> Ran A_1 = {<q*,.>=0})^{-1} satisfies ||S|| =: 1/gamma_1.
- H3 (transversality). sigma(Re) is the critical eigenvalue branch, and sigma'(Re_c) = <q*, L'(Re_c) q>, where L' = d/dRe L = nu' A + 2B(U_s',.). Assume Re sigma' != 0.
- H4 (functional setting). Y ⊂ Z are Hilbert spaces of harmonic sequences with the norm ||v||_Y^2 = sum_k ||v_k||_{Y_k}^2, where Y_k is the graph norm of A_k, so ||i k v_k||_Z <= c_tau ||v_k||_Y / w_c. B: Y x Y -> Z is bounded with ||B(u,v)||_Z <= b ||u||_Y ||v||_Y. L' and L'' are bounded Y -> Z.

CAVEAT on H2 (important). On the true exterior domain, the Oseen operator in unweighted L2 has essential spectrum touching 0. So A_0 = L_c is NOT boundedly invertible there, and gamma_off = 0. H2 holds for the truncated problem (R=100 with the DtN/Oseen outer rows, a finite-dimensional or compact-resolvent setting), or on the exterior domain only in Galdi-type weighted spaces (see GALDI_B.md and D3_EXTERIOR.md). Every bound below is conditional on H2 in whatever space the NK proof actually uses.

## 1. Rescaled formulation
Unknowns: X = (w, Omega, Re), with w in Y and the constraint <q*, w_1> = 0 (first-harmonic component of w orthogonal to q*). Parameter: eps > 0.
  u = U_s(Re) + eps v,   v = v0 + w,   v0 = q e^{i tau} + c.c.
Because F is exactly quadratic and U_s(Re) is an exact equilibrium, the following identity holds with no remainder:
  F(U_s + eps v, Re) = eps L(Re) v + eps^2 B(v,v),
so
  G(X; eps) := eps^{-1}[F(u,Re) - Omega d_tau u] = -Omega d_tau v + L(Re) v + eps B(v,v).     (1)
Normalisation. <q*, v_1> = 1 fixes both the amplitude (real part) and the phase (imaginary part). It is built into the unknown space, because v_1 = q + w_1 and <q*,w_1> = 0. This one complex condition replaces the separate phase and amplitude rows. The two real scalar unknowns (Omega, Re) match those two lost real equations.
Equivalently, with the constraint written as extra rows: Phi(X) = (G, Re<q*,w_1>, Im<q*,w_1>) = 0 on the unconstrained w.

Map to spec_orbit.py. That code uses phiref = q_om/|q_om|^2, which normalises by q, not by q*. The theory below still holds if the constraint is changed to <q, w_1> = 0: {<q,.>=0} is also a complement of ker A_1 = span q. The reduced inverse S is then replaced by S_q = (A_1 restricted to q^perp -> Ran A_1)^{-1}, with ||S_q|| <= ||S|| (1 + ||q*|| ||q||). The 2x2 solvability system of §2 does not change, because it only involves <q*,.> applied to the residual. Also note that spec_orbit's unknown is the unscaled u, so its Jacobian inherits the O(eps) singular value that the referee flagged. (1) removes it.

## 2. Invertibility of J0 = D_X G at eps=0, X0 = (0, w_c, Re_c)   [PROVED under H1-H4]
At eps = 0, G(X0;0) = -w_c d_tau v0 + L_c v0 = 0.
  J0[w, dOm, dRe] = (L_c - w_c d_tau) w - dOm d_tau v0 + dRe L' v0.
We solve J0 X = r = sum_k r_k e^{ik tau} (real, so r_{-k} = conj r_k). The system decouples by harmonic:
- k != +-1: A_k w_k = r_k, so w_k = A_k^{-1} r_k and ||w_k||_Y <= ||r_k||/gamma_off.
- k = 1: A_1 w_1 - i dOm q + dRe L'q = r_1. Apply <q*,.>. Then <q*,A_1 w_1> = 0, <q*,q> = 1 and <q*,L'q> = sigma', which gives
    dRe sigma' - i dOm = <q*, r_1> =: rho.
  In real form: dRe Re(sigma') = Re(rho) and dRe Im(sigma') - dOm = Im(rho). The determinant is -Re(sigma'), which is nonzero by H3. So
    dRe = Re(rho)/Re(sigma'),   dOm = dRe Im(sigma') - Im(rho).
  After that, r_1 + i dOm q - dRe L'q lies in Ran A_1, and w_1 = S(r_1 + i dOm q - dRe L'q) is the unique solution with <q*,w_1> = 0.
- k = -1: complex conjugate of the k = 1 case. It gives the same real (dOm, dRe) automatically.
So J0 is a bijection Y_c x R^2 -> Z (Y_c is the constrained space), and it is bounded by the estimates below. QED.
Remark: if Re sigma' = 0, the 2x2 block is singular. That is exactly the degenerate Hopf case, so H3 is necessary.

## 3. Explicit bound on ||J0^{-1}||   [PROVED under H1-H4]
Write s = |Re sigma'|, t = |Im sigma'|, Q = ||q*||_{Z*} (Q >= 1 because <q*,q> = 1 and ||q|| = 1), and ell = ||L'q||_Z. Then |rho| <= Q ||r_1||, and
  |dRe| <= (Q/s) ||r_1||,
  |dOm| <= Q (1 + t/s) ||r_1||,
  ||w_1||_Y <= (1/gamma_1) [1 + Q(1 + t/s) + ell Q/s] ||r_1||.
Take the product norm ||X|| = ||w||_Y + |dOm| + |dRe| (for the constrained w). Then
  M := ||J0^{-1}|| <= max{ 1/gamma_off ,  (1/gamma_1)[1 + Q(1+t/s) + ell Q/s] + Q(1 + (1+t)/s) }.     (2)
Here ||r_1|| <= ||r||_Z, and the +-1 pair contributes once through the real parametrisation. With an l2-over-harmonics norm the max can be sharpened, but (2) is enough.
Reading of (2): M grows like 1/s (transversality), like 1/gamma_1 and 1/gamma_off (spectral gap), and like Q (the conditioning of the critical mode). None of these depends on eps.

## 4. Uniform bound for small eps   [PROVED given the branch estimate (3)]
J(X;eps) = D_X G at X = (w, Omega, Re) is
  J = J0 + E,  E[w',dOm,dRe] = -(Omega - w_c) d_tau w' + (L(Re) - L_c) w' + 2 eps B(v,w')
                              - dOm d_tau w + dRe (L'(Re)(v) - L'_c v0) + eps dRe (d_Re B-terms; = 0 since B is Re-independent).
Bounds (H4):
  ||E|| <= c_tau |Omega - w_c|/w_c + ||L'||_sup |Re - Re_c| + 2 eps b ||v||_Y + c_tau ||w||_Y/w_c + ||L'||_sup ||w||_Y + ||L''||_sup |Re - Re_c| ||v0||_Y =: Delta.
On the supercritical branch, the Stuart-Landau / Lyapunov-Schmidt expansion gives
  Re - Re_c = mu2 eps^2 + O(eps^4),  Omega - w_c = O(eps^2),  ||w||_Y = O(eps)      (3)
(standard for simple Hopf with H1-H3. Here w = eps w^(1) + ..., and w^(1) lives in harmonics 0 and 2 and is given by A_0^{-1}, A_2^{-1} applied to B(v0,v0).) So Delta(eps) = D1 eps + O(eps^2) with
  D1 = 2 b ||v0||_Y + (c_tau/w_c + ||L'||) ||w^(1)||_Y.
Neumann: if M Delta(eps) <= 1/2, then ||J(X;eps)^{-1}|| <= 2M. Uniformly on the ball ||X - X0|| <= R0, one can take Delta <= D1 eps + (c_tau/w_c + ||L'|| + ||L''|| ||v0||) R0 + 2 b R0 eps. So
  beta := sup ||J^{-1}|| <= 2M  whenever  eps <= eps0,  R0 <= R0max, with M[(D1 + 2bR0) eps0 + (c_tau/w_c + ||L'|| + ||L''||)R0] <= 1/2.     (4)
Contrast: the unscaled Jacobian (spec_orbit mode 'eps') has smallest singular value ~ eps s, i.e. ||J^{-1}|| ~ 1/(eps s). (4) is O(1).

## 5. Newton-Kantorovich h(eps, seed error)   [PROVED as an inequality; inputs ESTIMATED]
D^2G is bounded on the ball by
  K := 2 eps b + 2 c_tau/w_c + 2 ||L'||_sup + ||L''||_sup (||v0|| + R0)   (Lipschitz constant of J)
K is O(1) and does NOT scale with eps. (The unrescaled K ~ b is O(1) too, but there beta ~ 1/eps.)
Take a seed X_s with Newton step size eta := ||J(X_s)^{-1} G(X_s)|| <= beta ||G(X_s)||. Then
  h = beta K eta <= 2 M K ||G(X_s;eps)||_Z.
(a) Trivial seed X_s = X0 = (w=0, w_c, Re_c). By (1), G(X0;eps) = eps B(v0,v0) exactly, so
  h0(eps) <= 2 M K b ||v0||^2 eps,   and h0 < 1/2  iff  eps < 1/(4 M K b ||v0||^2).
(b) Stuart-Landau seed X_SL = (eps w^(1), w_c + eps^2 Om2, Re_c + eps^2 mu2). The residual is O(eps^2), with
  ||G|| <= eps^2 [ b(2||v0|| ||w^(1)|| ) + |mu2| ||L'v0|| + |Om2| ||d_tau v0|| ] + O(eps^3),  so  h = O(eps^2).
(c) General seed with error delta = ||X_s - X*|| (X* the true zero):
  ||G(X_s)|| <= ||J(X*)|| delta + (K/2) delta^2 <= (||J0|| + Delta) delta + (K/2) delta^2,
  h(eps,delta) <= 2 M K [ (||J0|| + Delta(eps)) delta + K delta^2/2 ].
  The key point: the seed error enters linearly at O(1) cost, not delta/eps. An FD/spectral orbit converged to a rescaled residual of 1e-8 gives h ~ 2 M K 1e-8 (times the conditioning), which is harmless.
When h <= 1/2, a unique zero exists in the ball of radius r* = (1 - sqrt(1-2h))/(beta K) <= 2 eta around X_s. The physical-orbit error is eps r*, plus the error in U_s(Re) (steady certificate, already separate).

## 6. The Re = 50 issue (open)
The prize needs Re = 50 exactly. Formulation (1) takes eps as the parameter and Re as an unknown, so NK yields an orbit at Re(eps) with a rigorous enclosure of Re. To pin Re = 50, swap the roles: eps becomes an unknown and Re = 50 is fixed. The Jacobian column d_eps G = B(v,v), projected through the 2x2 system, gives d Re/d eps = 2 mu2 eps + ... . So the fixed-Re Jacobian has its smallest singular value ~ 2|mu2| eps s / (stuff): it is O(eps), not O(1). At eps(Re=50), which is not small (Re - Re_c ~ 2-5, ESTIMATED from HOPF_ROUTE/NIGHT_LOG), this is a fixed finite constant, not a degeneration. The remedy: first certify with eps as the parameter and Re enclosed, then use an interval / continuity argument in eps (the map eps -> Re(eps) is monotone with derivative bounded below by the certified 2 mu2 eps - O(eps^2)) to find eps with Re(eps) = 50. This is a 1-D intermediate-value step on top of two NK certificates. NOT yet written in detail.

## 7. Honest assessment
- PROVED (conditional on H1-H4): the exact identity (1), invertibility of J0 (§2), the explicit bound (2), uniform invertibility (4) for eps <= eps0, and the h formulas (§5).
- NOT verified: H2 on the actual function space. It fails in unweighted L2 on the exterior domain (essential spectrum at 0). It needs either the truncated domain plus a separate truncation-error argument, or Galdi weighted spaces. Also not verified: the numerical values of s = |Re sigma'|, gamma_1, gamma_off, Q, b, c_tau, mu2. None is certified. Rough scale guesses (ESTIMATED, not to be used): s ~ 1e-2 per unit Re (growth rate ~0.01-0.02 per unit Re near Re_c ~ 46-47), which makes M ~ Q/s ~ 1e2.
- KEY RISK: eps0 in (4) may be smaller than eps(Re=50). Re = 50 is about 3-4 units past Re_c, so eps is O(1) in the phiref normalisation (<phi,om1> ~ 1.10 from NIGHT_LOG). Whether M·Delta(eps(50)) <= 1/2 holds is unknown. If it fails, the uniform bound (4) must be replaced by a direct certified bound on ||J(X_s)^{-1}|| at the actual Re = 50 seed. That is still the rescaled J, which is well conditioned; the Hopf structure only guarantees that nothing degenerates as eps -> 0.
- No MORNING_RUNS entry proposed. None of the quantities above can be certified by a small computation that would by itself close a gap. The first certifiable quantities (s, gamma_1, Q on the truncated problem) still depend on H2 being settled in the right space first.
