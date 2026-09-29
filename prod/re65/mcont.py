"""§64's FOUR STEPS, IN ORDER.

(1) FIX THE MODE SELECTION. §64 found sigma(Re) oscillating between -0.088 and +0.019 at Re values 0.23
    apart -- two branches with nearly equal St (0.146) selected alternately by ST_TARGET. Replace it with
    EIGENVECTOR CONTINUATION: pick the mode once at the lowest Re, then at every subsequent Re select by
    overlap with the previous converged eigenvector (hopfom.modes already supports prev=). sigma(Re) must
    come out SMOOTH AND MONOTONE; if it does not, the tracking is still wrong and nothing below counts.
(2) SECANT ON sigma = 0 AND CONFIRM |sigma(Re_c)| < 1e-6 BEFORE SEEDING ANYTHING.
(3) RE-MEASURE sigma_min(J) AT Re_c -- this finally tests §63, which §64 could not.
(4) IF THE RATIO IS STILL ~1e-10, APPLY §9's RESCALING. §9 says the bordered Jacobian in (mu, Om) is
    [[-sigma',0],[-omega',1]] and the architecture only works after mu~ = sigma' mu, sending it to
    diag(-1,1). In the discrete Jacobian that is a COLUMN SCALING of the Re unknown. So scan
    sigma_min(J D) over D = diag(1,...,1, 1, d) and report whether the near-singularity is REMOVABLE by
    scaling. *** REMOVABLE => it is a units artefact and §9's rescaling is the whole fix. NOT REMOVABLE
    => a genuine degeneracy and §63's re-seed is not sufficient. That is the real question. ***
"""
import os, numpy as np, scipy.sparse.linalg as spla, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    """self-consistent lam_e at this Re, mode chosen by OVERLAP with prev (never by St)."""
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, ov = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


print("STEP 1: sigma(Re) by EIGENVECTOR CONTINUATION (Nr=%d Nt=%d R_n=%.0f)" % (Nr, Nt, Rn), flush=True)
Res = list(np.arange(20.0, 50.1, 2.0))
prev = None; tab = []
for Re in Res:
    a, psi, om, D0, le, vec = mode_at(Re, prev)
    ov = "" if prev is None else "  overlap %.4f" % (abs(np.vdot(prev, vec))/(np.linalg.norm(prev)*np.linalg.norm(vec)))
    print("   Re = %5.1f   sigma = %+.6f   Om = %.6f   St = %.4f%s" % (Re, le.real, le.imag, le.imag/np.pi, ov), flush=True)
    tab.append((Re, le.real, le.imag)); prev = vec
s = np.array([t[1] for t in tab])
mono = np.all(np.diff(s) > 0)
print("   sigma monotone increasing: %s   (must be True, or the tracking is still wrong)" % mono, flush=True)

print("\nSTEP 2: secant on sigma = 0", flush=True)
i = int(np.argmax(s > 0))
if i == 0 or s[0] > 0:
    print("   NO SIGN CHANGE IN [20,50] -- cannot proceed"); raise SystemExit
x0, y0 = tab[i-1][0], s[i-1]; x1, y1 = tab[i][0], s[i]
prev = None
for it in range(8):
    xm = x1 - y1*(x1-x0)/(y1-y0)
    a, psi, om, D0, le, vec = mode_at(xm, prev); ym = le.real; prev = vec
    print("   it %d  Re = %.6f  sigma = %+.3e  Om = %.6f" % (it, xm, ym, le.imag), flush=True)
    x0, y0, x1, y1 = x1, y1, xm, ym
    if abs(ym) < 1e-9: break
Rec, Om_c = x1, le.imag
print("   *** Re_c = %.6f   |sigma| = %.3e   Om_c = %.6f   St = %.4f ***" % (Rec, abs(y1), Om_c, Om_c/np.pi), flush=True)
if abs(y1) > 1e-6:
    print("   sigma(Re_c) NOT below 1e-6 -- STOPPING as §64 requires"); raise SystemExit

print("\nSTEP 3: sigma_min(J) at Re_c", flush=True)
a, psi0, om0, D0, le, vec = mode_at(Rec, prev)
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
print("   (§63 at Re=50: 4.7e-11 ; §64 at the bad seed: 7.3e-11)", flush=True)

print("\nSTEP 4: is the near-singularity REMOVABLE by scaling the Re column (§9's mu~ = sigma' mu)?", flush=True)
sp = (tab[i][1]-tab[i-1][1])/(tab[i][0]-tab[i-1][0])
print("   sigma' from the table = %.4e   =>  §9's scaling d = 1/sigma' = %.3e" % (sp, 1.0/sp), flush=True)
best = (0.0, None)
for d in (1.0, 1e1, 1e2, 1.0/sp, 1e4, 1.0/eps, 1e6, 1e8, 1e10):
    Jd = J.copy(); Jd[:, -1] *= d
    Sd = np.linalg.svd(Jd, compute_uv=False)
    r = Sd[-1]/Sd[0]
    if r > best[0]: best = (r, d)
    print("      d = %.3e   ratio = %.4e" % (d, r), flush=True)
print("   *** best ratio %.4e at d = %.3e ***" % best, flush=True)
print("   REMOVABLE (ratio -> 1e-3 or better) => units artefact, §9's rescaling IS the fix.", flush=True)
print("   NOT REMOVABLE => genuine degeneracy; the re-seed is not sufficient.", flush=True)
