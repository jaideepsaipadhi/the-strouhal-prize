"""THE CORRECTION CAN ONLY SHOW UP IN THE SELF-CONSISTENT EIGENVALUE. TEST IT THERE.

MY PREVIOUS PROBE WAS VACUOUS. lead()/s1fix set a.lam_e = 0 and solve the LINEAR pencil
(J(0) - lam B)x = 0. At lam_e = 0, t = 1 and the corrected symbol EQUALS the old one -- which the
regression test had already proved -- so fix=False and fix=True agreed to 2e-5. That comparison could
not have detected anything.

*** AND THAT IS ITSELF THE POINT. Using lam_e = 0 in the eigen-solve and using t = 1 are THE SAME
ERROR: both apply the STEADY far-field condition to an OSCILLATORY mode. The self-consistent iteration
(hopfom.modes) already repaired the z = mu R half; until today it never repaired the t half. ***

So the honest test is the SELF-CONSISTENT eigenvalue, fix=False vs fix=True, and it must be started
without a selection heuristic. This does that: take argmax(Re) of the lam_e = 0 spectrum (no selection
logic, nothing to go wrong), then iterate lam_e -> lam carrying the EIGENVECTOR. Selection-free at the
start, continuation thereafter, and the two arms differ only in the symbol.
"""
import numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom

Nr, Nt, Rn = 60, 32, 48.0


def selfconsistent(Re, fix, nev=10, itmax=18, relax=0.5, tol=1e-11):
    a, psi, om, D0, hist = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, fix=fix)
    if hist[-1] > 1e-8: return None
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    B = hopfom.Bmat(a)
    a.lam_e = 0.0; a.symbol()
    J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
    vals, vecs = spla.eigs(J, k=nev, M=B, sigma=0.02+0.45j, which='LM')
    i = int(np.argmax(vals.real))            # NO selection heuristic: the leading mode, full stop
    le, vec = vals[i], vecs[:, i]
    for _ in range(itmax):                   # now make the far field self-consistent in lam_e
        new, vec, _ = hopfom.modes(a, psi, om, le, nev, 0.02+0.45j, prev=vec)
        st = abs(new - le); le = le + relax*(new - le)
        if st < tol: break
    return le


print("SELF-CONSISTENT leading eigenvalue, %dx%d R_n=%.0f -- the only place the t-correction can act\n"
      % (Nr, Nt, Rn), flush=True)
print("    Re    sigma(fix=False)   sigma(fix=True)    d sigma      Om(False)   Om(True)", flush=True)
rows = {False: [], True: []}
for Re in (20.0, 30.0, 40.0, 50.0, 60.0):
    o = selfconsistent(Re, False); n = selfconsistent(Re, True)
    if o is None or n is None:
        print("   %5.1f   solve failed" % Re, flush=True); continue
    rows[False].append((Re, o.real)); rows[True].append((Re, n.real))
    print("   %5.1f    %+10.6f       %+10.6f     %+9.6f    %8.5f   %8.5f"
          % (Re, o.real, n.real, n.real - o.real, o.imag, n.imag), flush=True)

for fix in (False, True):
    r = rows[fix]
    for k in range(len(r)-1):
        if r[k][1] < 0 <= r[k+1][1]:
            x0, y0 = r[k]; x1, y1 = r[k+1]
            print("\n   fix=%-5s crosses at Re = %.2f" % (fix, x0 - y0*(x1-x0)/(y1-y0)), flush=True)
            break
    else:
        print("\n   fix=%-5s no crossing in [20,60]" % fix, flush=True)
print("   (literature 46.7; this grid is R_n=48 = 24 diameters, i.e. INSIDE the contaminated regime,", flush=True)
print("    so the question is only whether the t-correction moves it, not whether it lands at 46.7)", flush=True)
