"""TRACK THE LEADING EIGENVALUE ITSELF. NO SELECTION HEURISTIC AT ALL.

STAGE-1 OF recc2 SHOWED SOMETHING THAT KILLS THE MODE-MISIDENTIFICATION STORY. At Nr=53 Nt=32 R_n=32
the LEADING eigenvalue is already sigma = +0.0132 at Re = 30 (St 0.127), +0.0431 at Re = 45, +0.0623 at
Re = 60. It is unstable well below Re = 30, which is exactly the Re_c ~ 23-27 we kept reading. So we
were NOT following a spurious branch: the operator's genuine leading mode crosses at ~27, against a
literature 46.7. The error is in the LINEARISED OPERATOR, not in which eigenvalue we pick.

Two things this run settles, with no overlap logic anywhere -- it simply reports argmax(Re) of the
shift-inverted spectrum, so no selection bug can survive:
  (1) WHERE the leading mode crosses, on several (Nt, R_n). If Re_c moves with the grid, it is a
      discretisation artefact; if it sits near 27 on all of them, the operator is consistently wrong.
  (2) HOW CLUSTERED the spectrum is. Six modes inside St 0.116..0.132 with sigma spread only 0.1 is NOT
      what a clean exterior Hopf problem looks like -- one leading pair should stand well clear. A
      cluster that DENSIFIES with Nr is a discretised continuous/far-field spectrum, and a leading
      eigenvalue drawn from it is meaningless. The gap sigma_1 - sigma_2 is printed for that reason.
"""
import numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom

AM = 0.75


def lead(Nr, Nt, Rn, Re, nev=10):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = 0.0; a.symbol()
    J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
    vals, _ = spla.eigs(J, k=nev, M=hopfom.Bmat(a), sigma=0.02+0.45j, which='LM')
    o = np.argsort(-vals.real)
    return vals[o[0]], vals[o[1]], len([1 for v in vals if abs(abs(v.imag)/np.pi - 0.125) < 0.02])


print("leading eigenvalue (argmax Re), NO overlap selection, lam_e = 0\n")
print(" grid                 Re    sigma_1      Om_1     St_1    sigma_1-sigma_2   #modes St in .105-.145")
for (Nr, Nt, Rn) in ((53, 32, 32.0), (53, 40, 32.0), (66, 32, 32.0), (66, 32, 16.0), (80, 40, 48.0)):
    row = []
    for Re in (20.0, 25.0, 30.0, 40.0):
        try:
            v1, v2, nc = lead(Nr, Nt, Rn, Re)
        except Exception as e:
            print("   %3dx%3d R_n=%4.1f  Re=%4.1f  FAILED %s" % (Nr, Nt, Rn, Re, e), flush=True); continue
        print("  %3dx%3d R_n=%4.1f   %5.1f  %+9.5f  %8.5f  %6.4f     %+9.5f         %d"
              % (Nr, Nt, Rn, Re, v1.real, v1.imag, abs(v1.imag)/np.pi, v1.real - v2.real, nc), flush=True)
        row.append((Re, v1.real))
    s = [y for _, y in row]
    if len(s) >= 2 and min(s) < 0 < max(s):
        for k in range(len(row)-1):
            if row[k][1] < 0 <= row[k+1][1]:
                x0, y0 = row[k]; x1, y1 = row[k+1]
                print("      -> leading mode crosses zero near Re = %.2f" % (x0 - y0*(x1-x0)/(y1-y0)), flush=True)
    elif s and min(s) > 0:
        print("      -> already unstable at Re = 20", flush=True)
    print("", flush=True)
