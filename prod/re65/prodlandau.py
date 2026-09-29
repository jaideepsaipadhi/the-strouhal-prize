"""PRODUCTION-GRID LANDAU COEFFICIENT + THE CORRECTED ITEM-8 CLOSURE, IN ONE RUN.

THREE THINGS AT ONCE:
 (1) Re_c and c on a PRODUCTION grid (R_n = 32, where Re_c should be ~46.7 rather than the R_n = 8
     toy's 26.9), so that dRe to Re = 50 is the physical 3.3 and not 23.1.
 (2) THE ITEM-8 CLOSURE TABLE RERUN WITH THE CORRECT MODE. landau.py has been selecting the wrong
     Hopf branch since §65 -- at Re_c it reports sigma = -0.133303, the known spurious ST_TARGET
     value -- so EVERY item-8 number derived from it is suspect. This recomputes the closure
     4pq < (1-p-q)^2 from the correctly-selected mode.
 (3) The amplitude requirement on that grid.

*** A CORRECTION TO MY OWN FRAMING, MADE BEFORE THE RUN. §76 reported a_req = sqrt(dRe/c) = 12.4 and
called it the target. It is not. a = eps ||q_u||_X with ||q_u||_X = 0.3123, so a = 12.4 means
eps = 39.7, against a base state of ||X||_2 = 54.3 -- the "perturbation" would be the whole flow. The
normal form mu = c a^2 cannot hold there, so 12.4 is not a target, it is EVIDENCE THE EXTRAPOLATION IS
INVALID. What c legitimately says is how far the asymptotic description reaches: trusting it to
eps <~ 5 (about 10% of the base state) gives a <~ 1.6 and dRe <~ c a^2 ~ 0.05 -- the weakly-nonlinear
description covers roughly 1.5% of the distance from Re_c to Re = 50. This does NOT kill continuation,
which follows the true branch rather than the normal form; it kills the NUMBER 12.4 and replaces the
target with "follow the branch to Re = 50", the normal form contributing only the fact that the start
is slow and upward. ***

The reach estimate is printed for both grids so the claim is checkable rather than asserted.
"""
import os, numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom, landau

Nr = int(os.environ.get('PNR', '64')); Nt = int(os.environ.get('PNT', '48'))
Rn = float(os.environ.get('PRN', '32.0')); AM = float(os.environ.get('PAM', '0.75'))
CEFF = landau.CEFF


def mode_at(Re, prev=None, itmax=9, relax=0.6, tol=1e-12):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        st = abs(new-le); le = le + relax*(new-le)
        if st < tol: break
    return a, psi, om, D0, le, vec


print("=== PRODUCTION LANDAU  Nr=%d Nt=%d R_n=%.0f amap=%.2f ===" % (Nr, Nt, Rn, AM), flush=True)
prev = None; tab = []
for Re in (50.0, 56.0, 64.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
    tab.append((Re, le.real, le.imag))
    print("   Re = %5.1f  sigma = %+.6f  Om = %.6f  St = %.4f" % (Re, le.real, le.imag, le.imag/np.pi), flush=True)
s = np.array([t[1] for t in tab])
if not np.any(s > 0) or s[0] > 0:
    print("   no usable sign change -- widen the sweep"); raise SystemExit
i = int(np.argmax(s > 0))
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
for it in range(12):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi, om, D0, le, prev = mode_at(xm, prev); ym = le.real
    print("   secant %d  Re = %.8f  sigma = %+.3e" % (it, xm, ym), flush=True)
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-10: break
REC = x1
a, psi, om, D0, le, vec = mode_at(REC, prev)
Om = le.imag
print("\n*** Re_c = %.8f   sigma = %+.3e   Om_c = %.8f   St = %.6f ***"
      % (REC, le.real, Om, Om/np.pi), flush=True)
if abs(le.real) > 1e-7:
    print("   GATE FAILED (sigma not 0) -- refusing to compute ell"); raise SystemExit

q, p, rq, rp = landau.eig_pair(a, psi, om, le)
B = hopfom.Bmat(a)
den = np.vdot(p, B @ q)
print("null vectors: |A q| = %.2e  |A^H p| = %.2e   <p,Bq> = %+.4e %+.4ej"
      % (rq, rp, den.real, den.imag), flush=True)

A20 = spla.spsolve(landau.Aop(a, psi, om, 2j*Om), -landau.Q(a, q, q))
A00 = spla.spsolve(landau.Aop(a, psi, om, 0.0), -2.0*landau.Q(a, q, q.conj()))
ell = np.vdot(p, 2.0*landau.Q(a, q.conj(), A20) + 2.0*landau.Q(a, q, A00))/den
print("\n*** ell = %+.6e %+.6ej   Re(ell) = %+.6e  ->  %s ***"
      % (ell.real, ell.imag, ell.real, "SUPERCRITICAL" if ell.real < 0 else "SUBCRITICAL"), flush=True)

h = 2e-2
_, _, _, _, lp, _ = mode_at(REC+h, vec)
_, _, _, _, lm, _ = mode_at(REC-h, vec)
sp_ = (lp.real - lm.real)/(2*h)
print("sigma' = %+.6e" % sp_, flush=True)
if ell.real >= 0 or sp_ <= 0:
    print("*** SUBCRITICAL on the production grid -- the eps-continuation route from Re_c cannot", flush=True)
    print("    reach [50,1000]. That would be decisive. ***", flush=True); raise SystemExit

W = landau.Wgt(a)
nq = landau.xnorm_u(a, landau.split(a, q)[0], W)
n00 = landau.xnorm_u(a, landau.split(a, A00)[0], W)
n20 = landau.xnorm_u(a, landau.split(a, A20)[0], W)
c = (-ell.real/sp_)/nq**2
print("||q_u||_X = %.6e  ||A00_u||_X = %.6e  ||A20_u||_X = %.6e" % (nq, n00, n20), flush=True)
print("\n*** c = %+.6e   (R_n=8 toy gave +2.141471e-02) ***" % c, flush=True)

dRe = 50.0 - REC
print("\nAMPLITUDE ARITHMETIC ON THIS GRID:", flush=True)
print("   dRe to Re = 50 : %.4f" % dRe, flush=True)
print("   a_req = sqrt(dRe/c) = %.4f   -> eps_req = a_req/||q_u||_X = %.4f" % ((dRe/c)**0.5, (dRe/c)**0.5/nq), flush=True)
nbase = np.linalg.norm(np.concatenate([psi.ravel(), om.ravel()]))
print("   ||base state||_2 = %.4f   so eps_req is %.1f%% of the base state" % (nbase, 100*((dRe/c)**0.5/nq)/nbase), flush=True)
eps_ok = 0.10*nbase
print("   REACH OF THE NORMAL FORM: trusting it to eps <= 10%% of the base (eps = %.3f) gives" % eps_ok, flush=True)
print("      a <= %.4f  and  dRe <= c a^2 = %.5f   i.e. %.2f%% of the way to Re = 50"
      % (eps_ok*nq, c*(eps_ok*nq)**2, 100*c*(eps_ok*nq)**2/dRe), flush=True)

print("\nITEM-8 CLOSURE, RECOMPUTED ON THE CORRECT MODE  (C_eff = %.3f):" % CEFF, flush=True)
print("   mu    Re_targ    eps       a          b          p        q       4pq      (1-p-q)^2  CLOSES?", flush=True)
for mu in (0.01, 0.05, 0.2, 1.0, dRe):
    eps = np.sqrt(mu*sp_/(-ell.real))
    aa = eps*nq; bb = eps*eps*max(n00, n20)
    P, QQ = 2*CEFF*aa, 2*CEFF*bb
    lhs, rhs = 4*P*QQ, (1-P-QQ)**2
    print("  %6.3f  %7.3f  %9.4f  %9.4f  %9.4f  %7.3f  %7.3f  %9.3f  %9.3f   %s"
          % (mu, REC+mu, eps, aa, bb, P, QQ, lhs, rhs,
             "YES" if (lhs < rhs and P+QQ < 1) else "NO"), flush=True)
print("\n   the largest mu that CLOSES is the honest reach of the single-ball argument on this grid.", flush=True)
