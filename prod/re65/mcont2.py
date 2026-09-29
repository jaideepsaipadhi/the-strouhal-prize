"""mcont.py STEPS 2-4, WITH THE SELF-INFLICTED BUG FIXED.

STEP 1 WORKED AND IS NOT REPEATED IN FULL: eigenvector continuation gave a SMOOTH, MONOTONE sigma(Re) --
-0.028721, -0.018906, -0.010456, -0.003056, +0.003519, ... +0.046871 over Re = 20..50 with overlaps
0.9996-0.9999. ST_TARGET was the whole of §64's branch jumping, and continuation cures it.

STEP 2 THEN FAILED, AND THE CAUSE WAS MINE: before the secant loop I set `prev = None`, THROWING AWAY THE
CONTINUED EIGENVECTOR, so the first secant evaluation fell back on ST_TARGET and returned sigma = -0.1333
instead of the branch's ~-0.0007. The secant was then built on garbage and ran to Re = 630 with Om = 0
and Om = -1.33. Same class of error as ST_TARGET itself: LOSING THE CONTINUATION. Here the vector is
carried through every evaluation, including the secant.

The Step-1 table brackets tightly -- sigma(26) = -0.003056, sigma(28) = +0.003519 -- so Re_c ~ 26.93.
"""
import numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("STEP 1 (short): continue from Re = 20 up to the bracket, KEEPING the eigenvector", flush=True)
prev = None; tab = []
for Re in (20.0, 22.0, 24.0, 26.0, 28.0):
    a, psi, om, D0, le, vec = mode_at(Re, prev)
    print("   Re = %5.1f  sigma = %+.6f  Om = %.6f" % (Re, le.real, le.imag), flush=True)
    tab.append((Re, le.real, le.imag, vec)); prev = vec

sp = (tab[4][1]-tab[3][1])/(tab[4][0]-tab[3][0])
print("   sigma' = %.6e" % sp, flush=True)

print("\nSTEP 2: secant on sigma = 0, CARRYING the eigenvector through every evaluation", flush=True)
x0, y0, v0 = tab[3][0], tab[3][1], tab[3][3]
x1, y1 = tab[4][0], tab[4][1]
prev = v0
for it in range(8):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi0, om0, D0, le, vec = mode_at(xm, prev); ym = le.real; prev = vec
    print("   it %d  Re = %.6f  sigma = %+.4e  Om = %.6f" % (it, xm, ym, le.imag), flush=True)
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-9: break
Rec, Om_c = x1, le.imag
print("   *** Re_c = %.6f   |sigma| = %.3e   Om_c = %.6f   St = %.4f ***"
      % (Rec, abs(y1), Om_c, Om_c/np.pi), flush=True)
if abs(y1) > 1e-6:
    print("   sigma(Re_c) NOT below 1e-6 -- STOPPING as §64 requires"); raise SystemExit

print("\nSTEP 3: sigma_min(J) at Re_c -- the test §64 could not run", flush=True)
n = a.n; om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
N = 2*n*(K+1) + 3
X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel(); X[-3] = D0; X[-2] = Om_c; X[-1] = Rec
eps = 5e-4
X[2*n:3*n] = eps*vec[:n]/np.linalg.norm(vec[n:2*n]); X[3*n:4*n] = eps*om1
F = orbit.resid(a, X, eps, phi)
J = np.empty((N, N), complex); t = 1e-5
for j in range(N):
    e = np.zeros(N, complex); e[j] = 1.0
    J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
S = np.linalg.svd(J, compute_uv=False)
print("   |F| = %.4e   sigma_max = %.4e  sigma_min = %.4e  RATIO = %.4e"
      % (np.abs(F).max(), S[0], S[-1], S[-1]/S[0]), flush=True)
print("   (§63 at Re=50: 4.7e-11 ;  §64 at the bad seed: 7.3e-11)", flush=True)

print("\nSTEP 4: is it REMOVABLE by scaling the Re column? (§9's mu~ = sigma' mu)", flush=True)
print("   sigma' = %.4e  =>  §9's d = 1/sigma' = %.3e ;  1/eps = %.3e" % (sp, 1/sp, 1/eps), flush=True)
best = (0.0, None)
for d in (1.0, 1e1, 1e2, 1/sp, 1e4, 1/eps, 1e6, 1e8, 1e10, 1e12):
    Jd = J.copy(); Jd[:, -1] *= d
    r = (lambda z: z[-1]/z[0])(np.linalg.svd(Jd, compute_uv=False))
    if r > best[0]: best = (r, d)
    print("      d = %.3e   ratio = %.4e" % (d, r), flush=True)
print("   *** best ratio %.4e at d = %.3e ***" % best, flush=True)
print("   REMOVABLE (>= ~1e-3) => units artefact and §9's rescaling IS the fix.", flush=True)
print("   NOT REMOVABLE      => genuine degeneracy; the re-seed is not sufficient.", flush=True)
