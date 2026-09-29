"""STAGE 1 DONE PROPERLY: argmax(Re) OF THE SPECTRUM, NO SELECTION LOGIC, fix=False vs fix=True.

gap0.py's stage 1 was MY BUG: it cold-started the bracket search with prev=None, so the first
eigen-solve selected by proximity to the shift -- the §65 failure at the anchor -- and both arms lost
the mode. The falsification test of §81 cannot use a tracker at all. It uses the same probe that
settled §80: take argmax(Re) of the shift-inverted spectrum, which no selection bug can survive.

THE PREDICTION UNDER TEST (§81, stated before the code was touched): with the symbol corrected,
R_n = 48 -- 25 diameters, inside the contaminated regime, which gave a crossing at ~26 with the old
symbol -- must RECOVER toward 46.7, because REFLECTION rather than DISTANCE was the mechanism.
At Re = 20 the wake is globally stable, so sigma_1 < 0 is a correctness requirement in both arms.
"""
import numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom


def lead(Nr, Nt, Rn, Re, fix, nev=10):
    a, psi, om, D0, hist = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, fix=fix)
    if hist[-1] > 1e-8: return None
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = 0.0; a.symbol()
    J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
    vals, _ = spla.eigs(J, k=nev, M=hopfom.Bmat(a), sigma=0.02+0.45j, which='LM')
    o = np.argsort(-vals.real)
    return vals[o[0]], vals[o[1]]


for (Nr, Nt, Rn) in ((80, 40, 48.0), (95, 40, 100.0)):
    print("\n=== %dx%d  R_n = %.0f  (%.0f diameters) ===" % (Nr, Nt, Rn, Rn/2), flush=True)
    print("   fix     Re    sigma_1      Om_1     St_1     gap s1-s2", flush=True)
    for fix in (False, True):
        row = []
        for Re in (20.0, 35.0, 45.0, 50.0, 60.0):
            out = lead(Nr, Nt, Rn, Re, fix)
            if out is None: continue
            v1, v2 = out; row.append((Re, v1.real))
            print("   %-5s %5.1f  %+9.5f  %8.5f  %6.4f   %+9.5f"
                  % (fix, Re, v1.real, v1.imag, abs(v1.imag)/np.pi, v1.real - v2.real), flush=True)
        for k in range(len(row)-1):
            if row[k][1] < 0 <= row[k+1][1]:
                x0, y0 = row[k]; x1, y1 = row[k+1]
                print("   *** fix=%s CROSSES AT Re = %.2f   (literature 46.7) ***" % (fix, x0 - y0*(x1-x0)/(y1-y0)), flush=True)
                break
        else:
            print("   fix=%s: no crossing in [20,60]" % fix, flush=True)
