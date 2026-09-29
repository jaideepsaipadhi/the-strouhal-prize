"""THE LANDAU COEFFICIENT, ON THE CORRECT MODE. landau.py's MACHINERY, §65's MODE SELECTION.

landau.py (written for item 8, before §65) computes exactly the right object -- the normal-form
coefficient ell from the Fredholm alternative, with
        A(2i Om) A20 = -Q(q,q),   A(0) A00 = -2Q(q,qbar),
        ell = <p, 2Q(qbar,A20) + 2Q(q,A00)> / <p, B q>,   mu = -Re(ell) eps^2 / sigma',
so that  c = -Re(ell)/sigma'  in the mu = c a^2 normalisation with a = eps ||q_u||_X.

*** BUT IT SELECTS THE MODE WITH hopfom.hopf, WHICH PREDATES §65's FIX, AND IT PICKS THE WRONG BRANCH.
Run at Re = 26.90181490 it reports sigma = -0.133303, Omega = 0.456867 -- and -0.1333 is EXACTLY the
spurious ST_TARGET value §65 recorded ("returned sigma = -0.1333 instead of the branch's ~-0.0007").
At the true Re_c, sigma MUST be 0 and Om_c = 0.46072378. Its ell, and its sigma' = 1.830585e-03
against the correct 3.2018e-03, are both computed on the wrong branch and are meaningless. ***

THIS DRIVER keeps every formula from landau.py and replaces ONLY the mode selection, using eigenvector
continuation (overlap with the previous converged mode, never St proximity). The gate is explicit: the
eigenvalue at Re_c must have |sigma| < 1e-9 and Om = 0.46072378 before anything downstream is printed.

WHY THIS CLOSES GAP 1c WITHOUT ANY CONTINUATION: c is a LOCAL quantity at the bifurcation point, three
sparse solves, no amplitude crawl and no noise floor. It fixes the branch DIRECTION rigorously, and
a_required = sqrt(dRe/c) replaces §75's bound-derived estimate a >= 3.02 with an actual number.
   c > 0 : supercritical, the branch runs UP in Re, and a_req is the exact factor to cover.
   c < 0 : subcritical -- the branch leaves Re_c DOWNWARD and the eps-continuation route to [50,1000]
           is dead, which is the most valuable negative available here.
"""
import numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom, landau

Nr, Nt, Rn, AM = 24, 20, 8.0, 0.60
REC = 26.90181490; OMC_EXPECT = 0.46072378


def mode_at(Re, prev=None, itmax=14, relax=0.6, tol=1e-12):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        st = abs(new-le); le = le + relax*(new-le)
        if st < tol: break
    return a, psi, om, D0, le, vec


prev = None
for Re in (20.0, 23.0, 26.0):
    a, psi, om, D0, le, prev = mode_at(Re, prev)
a, psi, om, D0, le, vec = mode_at(REC, prev)
Om = le.imag
print("MODE AT Re_c BY EIGENVECTOR CONTINUATION:", flush=True)
print("   sigma = %+.4e   Om = %.8f   (expected 0 and %.8f)" % (le.real, Om, OMC_EXPECT), flush=True)
if abs(le.real) > 1e-8 or abs(Om - OMC_EXPECT) > 1e-6:
    print("   *** GATE FAILED -- wrong branch, refusing to compute ell ***"); raise SystemExit
print("   gate passed.\n", flush=True)

q, p, rq, rp = landau.eig_pair(a, psi, om, le)
B = hopfom.Bmat(a)
den = np.vdot(p, B @ q)
print("null vectors: |A q| = %.2e  |A^H p| = %.2e   <p,Bq> = %+.4e %+.4ej"
      % (rq, rp, den.real, den.imag), flush=True)

N20 = landau.Q(a, q, q)
N00 = 2.0*landau.Q(a, q, q.conj())
A20 = spla.spsolve(landau.Aop(a, psi, om, 2j*Om), -N20)
A00 = spla.spsolve(landau.Aop(a, psi, om, 0.0), -N00)
print("second order: |A20| = %.3e  |A00| = %.3e  (|q| = %.3e)"
      % (np.linalg.norm(A20), np.linalg.norm(A00), np.linalg.norm(q)), flush=True)

cub = 2.0*landau.Q(a, q.conj(), A20) + 2.0*landau.Q(a, q, A00)
ell = np.vdot(p, cub)/den
print("\n*** ell = %+.6e %+.6ej    Re(ell) = %+.6e  ->  %s ***"
      % (ell.real, ell.imag, ell.real,
         "SUPERCRITICAL" if ell.real < 0 else "SUBCRITICAL"), flush=True)

h = 1e-3
_, _, _, _, lp, _ = mode_at(REC+h, vec)
_, _, _, _, lm, _ = mode_at(REC-h, vec)
sp_ = (lp.real - lm.real)/(2*h)
print("sigma' = %+.6e   (continuation gave 3.2018e-03)" % sp_, flush=True)

if ell.real >= 0 or sp_ <= 0:
    print("\n*** SUBCRITICAL (or non-transversal): the periodic branch leaves Re_c DOWNWARD.", flush=True)
    print("    The eps-continuation route from Re_c CANNOT reach [50,1000]. ***", flush=True)
    raise SystemExit

W = landau.Wgt(a)
nq = landau.xnorm_u(a, landau.split(a, q)[0], W)
# mu = -Re(ell) eps^2 / sigma' and a = eps ||q_u||_X  =>  mu = c a^2 with
c = (-ell.real/sp_)/nq**2
print("||q_u||_X = %.6e" % nq, flush=True)
print("\n*** LANDAU COEFFICIENT in the mu = c a^2 normalisation:  c = %+.6e ***" % c, flush=True)
for dRe, tag in ((3.3, "Re=50 from the physical Re_c ~ 46.7"),
                 (23.1, "Re=50 from THIS grid's Re_c = 26.9")):
    print("   a_required = sqrt(%.2f/c) = %.4f      [%s]" % (dRe, (dRe/c)**0.5, tag), flush=True)
print("   current a = 0.1448  ->  factor %.1f short (dRe = 3.3)" % ((3.3/c)**0.5/0.1448), flush=True)
print("   (§75's bound-derived estimate was a >= 3.02)", flush=True)
