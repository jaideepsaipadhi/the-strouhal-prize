"""GAP 1: STOP INFERRING, MEASURE THE NULL VECTOR.

border.py ESTABLISHED, to roundoff:
    dF_1/dD = 0 EXACTLY ; the (Om,Re)x(ampR,ampI) corner is IDENTICALLY ZERO ; ||dF_1/d(Om,Re)|| =
    4.244e-04 = eps*0.85, i.e. O(eps) ; and sigma_min ~ eps^1 with fitted p = 1.0000 EXACTLY.
It also REFUTED the p = 2 power count, and its fixes (ii)/(iii) were written with the change of variable
INVERTED (om_1 = eps v_1 MULTIPLIES the k=1 columns by eps; border.py divided), so those two numbers say
nothing and are not repeated here.

THE ONE THING NOT YET MEASURED IS THE NULL VECTOR ITSELF. ||b_Om|| = 4.2e-4 but sigma_min = 6.4e-8 --
four orders apart -- so the near-kernel is NOT 'a small column'. It must be a COMBINATION in which the
Om column is cancelled against the k=1 block, leaving only the part of b_Om that cannot be cancelled.
At Re_c the k=1 block L_1 is EXACTLY SINGULAR by construction (that is what sigma(Re_c) = 0 means), with
right null vector q (the Hopf mode) and left null vector p. The uncancellable residue is then

        sigma_min  ~  eps * |<p, b_Om>| / ||v||

and Sec 9's 2x2 corner [[-sigma',0],[-omega',1]] is precisely the matrix of <p,b_Re>, <p,b_Om>. So the
quantities that decide everything are <p,b_Om>, <p,b_Re>, <phi,q>, and they are all computable here.

WHAT THIS RUN REPORTS, all of it measurement and none of it inference:
  1. the right null vector of J, decomposed by block (psi_0, om_0, psi_1, om_1, D, Om, Re) and, inside
     om_1, its overlap with the Hopf mode q -- if the null vector IS q plus scalars, that names it;
  2. the left null vector too, since the obstruction is a LEFT null quantity;
  3. p and q from L_1 directly (the k=1 diagonal block of J), and the three scalars <p,b_Om>, <p,b_Re>,
     <phi,q> -- and whether the Sec 9 2x2 built from them has determinant ~ -sigma' as the architecture
     claims, or is degenerate;
  4. a scan of the Om COLUMN alone. mcont2.py step 4 scanned `Jd[:,-1] *= d`, and with X[-2] = Om,
     X[-1] = Re that is the Re column. Re appears at k=0 through nu = 2/Re so its column is O(1) and
     scaling it cannot help -- which is exactly the factor 3 it got. The Om column is the O(eps) one and
     it has NEVER been scanned. This settles whether that was simply the wrong column.
  5. the change of variable done in the CORRECT direction: k=1 columns *= eps, amplitude rows /= eps.
"""
import numpy as np, steadyom, hopfom, orbit

orbit.K = 1; orbit.Nr = 24; orbit.Nt = 20; orbit.Rn = 8.0; orbit.AM = 0.60
K, Nr, Nt, Rn, AM = orbit.K, orbit.Nr, orbit.Nt, orbit.Rn, orbit.AM
REC = 26.901815; SP = 3.2876e-03


def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
        step = abs(new-le); le = le + relax*(new-le)
        if step < tol: break
    return a, psi, om, D0, le, vec


prev = None
for Re in (20.0, 22.0, 24.0, 26.0):
    a, psi0, om0, D0, le, prev = mode_at(Re, prev)
a, psi0, om0, D0, le, vec = mode_at(REC, prev)
n = a.n; Om_c = le.imag
om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
N = 2*n*(K+1) + 3
eps = 5e-4
print("Re_c = %.6f  sigma = %+.3e  Om_c = %.6f  eps = %.1e  N = %d"
      % (REC, le.real, Om_c, eps, N), flush=True)

X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
X[-3] = D0; X[-2] = Om_c; X[-1] = REC
X[2*n:3*n] = eps*ps1; X[3*n:4*n] = eps*om1
F = orbit.resid(a, X, eps, phi)
J = np.empty((N, N), complex); t = 1e-5
for j in range(N):
    e = np.zeros(N, complex); e[j] = 1.0
    J[:, j] = (orbit.resid(a, X + t*e, eps, phi) - F)/t
print("J formed, |F| = %.3e" % np.abs(F).max(), flush=True)

U, S, Vh = np.linalg.svd(J)
print("s_max = %.6e  s_min = %.6e  ratio = %.4e" % (S[0], S[-1], S[-1]/S[0]), flush=True)
print("smallest six: " + "  ".join("%.4e" % s for s in S[-6:]), flush=True)

BL = [("psi_0", slice(0, n)), ("om_0", slice(n, 2*n)),
      ("psi_1", slice(2*n, 3*n)), ("om_1", slice(3*n, 4*n))]
for nm, v, lbl in (("RIGHT", Vh[-1].conj(), "columns"), ("LEFT", U[:, -1], "rows")):
    tot = np.linalg.norm(v)
    parts = ["%s %.4f" % (b, np.linalg.norm(v[s])/tot) for b, s in BL]
    parts += ["D %.4f" % (abs(v[-3])/tot), "Om %.4f" % (abs(v[-2])/tot), "Re %.4f" % (abs(v[-1])/tot)]
    print("\n%s null vector (%s): " % (nm, lbl) + " | ".join(parts), flush=True)
    w = v[3*n:4*n]
    if np.linalg.norm(w) > 0:
        print("   |<om_1 part, Hopf mode q>| = %.6f  (1 = it IS the Hopf mode)"
              % (abs(np.vdot(om1, w))/np.linalg.norm(w)), flush=True)

print("\n--- L_1 = the k=1 diagonal block, which must be EXACTLY singular at Re_c ---", flush=True)
L1 = J[2*n:4*n, 2*n:4*n]
U1, S1, V1h = np.linalg.svd(L1)
print("  s_max(L_1) = %.4e  s_min(L_1) = %.4e  ratio = %.4e" % (S1[0], S1[-1], S1[-1]/S1[0]), flush=True)
q = V1h[-1].conj(); p = U1[:, -1]
print("  |<phi, q_om>| = %.6e   (must be nonzero, or the amplitude row cannot block q)"
      % abs(np.vdot(phi, q[n:])), flush=True)

bOm = J[2*n:4*n, -2]; bRe = J[2*n:4*n, -1]
pbO = np.vdot(p, bOm); pbR = np.vdot(p, bRe)
print("  ||b_Om|| = %.4e   ||b_Re|| = %.4e" % (np.linalg.norm(bOm), np.linalg.norm(bRe)), flush=True)
print("  <p,b_Om> = %.4e   <p,b_Re> = %.4e" % (abs(pbO), abs(pbR)), flush=True)
M2 = np.array([[pbR, pbO], [np.vdot(phi, q[n:]), 0.0]])
print("  Sec 9's 2x2 from measured quantities: |det| = %.4e ; sigma'*eps = %.4e"
      % (abs(np.linalg.det(M2)), SP*eps), flush=True)

print("\n--- 4. the Om COLUMN scan, which mcont2 never ran (it scanned Re) ---", flush=True)
for d in (1.0, 1e1, 1e2, 1e3, 1/eps, 1e4, 1e5, 1e6, 1e8):
    Jd = J.copy(); Jd[:, -2] *= d
    s = np.linalg.svd(Jd, compute_uv=False)
    print("   d_Om = %.3e   ratio = %.4e" % (d, s[-1]/s[0]), flush=True)
print("   (for contrast, the Re column mcont2 DID scan)", flush=True)
for d in (1e2, 1/eps):
    Jd = J.copy(); Jd[:, -1] *= d
    s = np.linalg.svd(Jd, compute_uv=False)
    print("   d_Re = %.3e   ratio = %.4e" % (d, s[-1]/s[0]), flush=True)

print("\n--- 5. om_1 = eps v_1 IN THE CORRECT DIRECTION: k=1 cols *= eps, amp rows /= eps ---", flush=True)
J5 = J.copy(); J5[:, 2*n:4*n] *= eps; J5[-2:, :] /= eps
s = np.linalg.svd(J5, compute_uv=False)
print("   ratio = %.4e" % (s[-1]/s[0]), flush=True)
J6 = J.copy(); J6[:, 2*n:4*n] *= eps; J6[-2:, :] /= eps; J6[:, -2] /= eps
s = np.linalg.svd(J6, compute_uv=False)
print("   + Om column /eps : ratio = %.4e" % (s[-1]/s[0]), flush=True)
print("\n   sigma' = %.4e is the ratio a healthy bordered system should reach" % SP, flush=True)
